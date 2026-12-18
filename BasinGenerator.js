/**
 * Basin Tile Generator
 *
 * Divides infinite terrain into rough hydrological basins / tectonic plates using
 * fixed world-aligned tiles so borders stay deterministic regardless of exploration order.
 *
 * How it works:
 * 1. Samples coarse surface height across a fixed tile plus an outer halo and builds
 *    a summed-area table to measure how high terrain rises above its surroundings.
 * 2. Places one deterministic seed per cell (snapped to the closest low shoreline if
 *    the cell has both land and ocean, otherwise the lowest sampled point).
 * 3. Runs an 8-way weighted Dijkstra flood fill at macro resolution where high ridges
 *    and open water cost more to cross than valleys, then absorbs fully enclosed mini-basins.
 * 4. Refines only the macro pixels sitting on a border down to fine resolution, absorbs
 *    any fine-scale enclaves, and crops the result into a compact palette-indexed tile.
 */

import { BASIN_CONFIG } from "./basinConfig.js";

// Cardinal and 8-way grid offsets
const DIRS_4 = [
    [0, -1],
    [1, 0],
    [0, 1],
    [-1, 0],
];

const DIRS_8 = [
    [0, -1, 1.0],
    [1, 0, 1.0],
    [0, 1, 1.0],
    [-1, 0, 1.0],
    [1, -1, Math.SQRT2],
    [1, 1, Math.SQRT2],
    [-1, 1, Math.SQRT2],
    [-1, -1, Math.SQRT2],
];

// Parallel-array binary min-heap to avoid node allocations during Dijkstra
export class MinHeap {
    constructor() {
        this.keys = [];
        this.priorities = [];
    }

    push(key, priority) {
        this.keys.push(key);
        this.priorities.push(priority);
        this.siftUp(this.keys.length - 1);
    }

    peekPriority() {
        return this.priorities[0];
    }

    pop() {
        const top = this.keys[0];
        const lastKey = this.keys.pop();
        const lastPri = this.priorities.pop();

        if (this.keys.length > 0) {
            this.keys[0] = lastKey;
            this.priorities[0] = lastPri;
            this.siftDown(0);
        }
        return top;
    }

    get isEmpty() {
        return this.keys.length === 0;
    }

    siftUp(i) {
        const key = this.keys[i];
        const pri = this.priorities[i];

        while (i > 0) {
            const parent = (i - 1) >> 1;
            if (pri >= this.priorities[parent]) break;
            this.keys[i] = this.keys[parent];
            this.priorities[i] = this.priorities[parent];
            i = parent;
        }
        this.keys[i] = key;
        this.priorities[i] = pri;
    }

    siftDown(i) {
        const len = this.keys.length;
        const key = this.keys[i];
        const pri = this.priorities[i];

        while (true) {
            const left = (i << 1) + 1;
            const right = left + 1;
            let smallest = -1;

            if (left < len && this.priorities[left] < pri) {
                smallest = left;
            }
            if (right < len && this.priorities[right] < (smallest === -1 ? pri : this.priorities[left])) {
                smallest = right;
            }
            if (smallest === -1) break;

            this.keys[i] = this.keys[smallest];
            this.priorities[i] = this.priorities[smallest];
            i = smallest;
        }
        this.keys[i] = key;
        this.priorities[i] = pri;
    }
}

// Deterministic 64-bit SplitMix RNG so cell probes don't depend on external libraries
function makeCellRng(seed) {
    let state = BigInt.asUintN(64, BigInt(seed));
    return () => {
        state = BigInt.asUintN(64, state + 0x9e3779b97f4a7c15n);
        let z = state;
        z = BigInt.asUintN(64, (z ^ (z >> 30n)) * 0xbf58476d1ce4e5b9n);
        z = BigInt.asUintN(64, (z ^ (z >> 27n)) * 0x94d049bb133111ebn);
        z = z ^ (z >> 31n);
        return Number(z >> 40n) / 16777216;
    };
}

function yieldToBrowser() {
    return new Promise((resolve) => setTimeout(resolve, 0));
}

// Fast O(1) lookup against a stitched basin mask
export function isPointInBasin(x, z, basin) {
    const mx = Math.floor((x - basin.minX) / basin.res);
    const my = Math.floor((z - basin.minZ) / basin.res);
    if (mx < 0 || mx >= basin.width || my < 0 || my >= basin.height) return false;
    return basin.mask[my * basin.width + mx] === 1;
}

// Core traversal cost shared between Stage 1 (macro) and Stage 2 (border band)
function getTerrainCost(elev, meanHeight, seaLevel, cfg) {
    if (elev < seaLevel) {
        const depth = seaLevel - elev;
        const shallow = Math.min(1, depth / cfg.SHALLOW_DEPTH);
        const deep = Math.min(1, depth / cfg.DEEP_DEPTH);
        const oceanFactor = shallow * cfg.SHALLOW_WEIGHT + deep * (1 - cfg.SHALLOW_WEIGHT);
        return 1 + oceanFactor * cfg.OCEAN_PENALTY;
    }

    const prominence = Math.max(0, elev - meanHeight);
    const normElev = Math.max(0, (elev - seaLevel) / cfg.ELEVATION_SCALE);
    const normProm = Math.max(0, prominence / cfg.PROMINENCE_SCALE);

    const ridgeScore = Math.min(
        cfg.MAX_RIDGE_SCORE,
        normElev * cfg.ELEVATION_WEIGHT + normProm * cfg.PROMINENCE_WEIGHT
    );
    const peakBoost = Math.min(
        cfg.MAX_RIDGE_SCORE,
        Math.max(ridgeScore, normProm * cfg.PEAK_BOOST_SCALE)
    );
    const score = ridgeScore * (1 - cfg.PEAK_BOOST_BLEND) + peakBoost * cfg.PEAK_BOOST_BLEND;

    return 1 + Math.pow(score, cfg.HEIGHT_EXPONENT) * cfg.MOUNTAIN_PENALTY;
}

// Bilinear lookup used when sampling the macro mean height during fine refinement
function sampleBilinear(grid, w, h, gx, gz) {
    const cx = Math.max(0, Math.min(w - 1, gx));
    const cz = Math.max(0, Math.min(h - 1, gz));
    const x0 = Math.floor(cx);
    const z0 = Math.floor(cz);
    const x1 = Math.min(w - 1, x0 + 1);
    const z1 = Math.min(h - 1, z0 + 1);
    const tx = cx - x0;
    const tz = cz - z0;

    const top = grid[z0 * w + x0] + (grid[z0 * w + x1] - grid[z0 * w + x0]) * tx;
    const bot = grid[z1 * w + x0] + (grid[z1 * w + x1] - grid[z1 * w + x0]) * tx;
    return top + (bot - top) * tz;
}

// Builds the macro cost grid using a sea-level-clamped summed-area table for prominence
function buildCostField(heightGrid, w, h, seaLevel, cfg) {
    const satW = w + 1;
    const sat = new Float64Array(satW * (h + 1));

    for (let y = 0; y < h; y++) {
        let rowSum = 0;
        for (let x = 0; x < w; x++) {
            rowSum += Math.max(seaLevel, heightGrid[y * w + x]);
            sat[(y + 1) * satW + (x + 1)] = sat[y * satW + (x + 1)] + rowSum;
        }
    }

    const boxMean = (cx, cy, radius) => {
        const x0 = Math.max(0, cx - radius);
        const y0 = Math.max(0, cy - radius);
        const x1 = Math.min(w - 1, cx + radius);
        const y1 = Math.min(h - 1, cy + radius);
        const sum =
            sat[(y1 + 1) * satW + (x1 + 1)] -
            sat[y0 * satW + (x1 + 1)] -
            sat[(y1 + 1) * satW + x0] +
            sat[y0 * satW + x0];
        return sum / ((x1 - x0 + 1) * (y1 - y0 + 1));
    };

    const cost = new Float32Array(w * h);
    const meanGrid = new Float32Array(w * h);
    const rSmall = Math.max(1, Math.round(cfg.LOCAL_MEAN_RADIUS / cfg.MACRO_RES));
    const rLarge = Math.max(2, Math.round(cfg.MASSIF_MEAN_RADIUS / cfg.MACRO_RES));
    const wSmall = cfg.LOCAL_MEAN_WEIGHT;
    const wLarge = 1 - wSmall;

    for (let y = 0; y < h; y++) {
        for (let x = 0; x < w; x++) {
            const idx = y * w + x;
            const meanH = boxMean(x, y, rSmall) * wSmall + boxMean(x, y, rLarge) * wLarge;
            meanGrid[idx] = meanH;
            cost[idx] = getTerrainCost(heightGrid[idx], meanH, seaLevel, cfg);
        }
    }

    return { cost, meanGrid };
}

// Binary search between an ocean point and land point to anchor coastal seeds on the shore
function findCoastline(oceanPt, landPt, sampler, steps) {
    let a = oceanPt;
    let b = landPt;
    for (let i = 0; i < steps; i++) {
        const mid = { x: (a.x + b.x) * 0.5, z: (a.z + b.z) * 0.5 };
        if (sampler.isOcean(mid.x, mid.z)) a = mid;
        else b = mid;
    }
    return b;
}

// Places one deterministic seed per macro cell using a stratified probe grid
function placeSeeds(bounds, startX, startZ, mW, mH, worldSeed, seaLevel, sampler, cfg) {
    const seeds = [];
    const cellSize = cfg.CELL_SIZE;
    const gridN = cfg.SEED_PROBE_GRID;
    const subSize = cellSize / gridN;
    const margin = cfg.SEED_JITTER_MARGIN;
    const jitterSpan = 1 - margin * 2;

    for (let cx = bounds.minC; cx <= bounds.maxC; cx++) {
        for (let cz = bounds.minR; cz <= bounds.maxR; cz++) {
            const cellHash = BigInt.asUintN(
                64,
                worldSeed ^ (BigInt(cx) * 0x9e3779b97f4a7c15n) ^ (BigInt(cz) * 0xbf58476d1ce4e5b9n)
            );
            const rng = makeCellRng(cellHash);

            const oceanPts = [];
            const landPts = [];
            let minLandH = Infinity;
            let landSink = { x: (cx + 0.5) * cellSize, z: (cz + 0.5) * cellSize };
            let minOceanH = Infinity;
            let oceanSink = { x: (cx + 0.5) * cellSize, z: (cz + 0.5) * cellSize };

            for (let gy = 0; gy < gridN; gy++) {
                for (let gx = 0; gx < gridN; gx++) {
                    const wx = cx * cellSize + (gx + margin + rng() * jitterSpan) * subSize;
                    const wz = cz * cellSize + (gy + margin + rng() * jitterSpan) * subSize;
                    const h = sampler.getHeight(wx, wz);

                    if (sampler.isOcean(wx, wz)) {
                        oceanPts.push({ x: wx, z: wz, h });
                        if (h < minOceanH) {
                            minOceanH = h;
                            oceanSink = { x: wx, z: wz };
                        }
                    } else {
                        landPts.push({ x: wx, z: wz, h });
                        if (h < minLandH) {
                            minLandH = h;
                            landSink = { x: wx, z: wz };
                        }
                    }
                }
            }

            let chosen;
            let isCoastal = false;
            let isOceanCell = false;

            if (oceanPts.length > 0 && landPts.length > 0) {
                // Pick the closest low-elevation land/ocean pair so bisection hits a natural bay
                let bestOcean = oceanPts[0];
                let bestLand = landPts[0];
                let bestScore = Infinity;

                for (const lp of landPts) {
                    const elevPenalty = Math.max(0, lp.h - seaLevel) * cfg.COAST_ELEV_PENALTY;
                    for (const op of oceanPts) {
                        const score = Math.hypot(lp.x - op.x, lp.z - op.z) + elevPenalty;
                        if (score < bestScore) {
                            bestScore = score;
                            bestLand = lp;
                            bestOcean = op;
                        }
                    }
                }

                chosen = findCoastline(bestOcean, bestLand, sampler, cfg.COAST_BISECT_STEPS);
                isCoastal = true;
            } else if (landPts.length > 0) {
                chosen = landSink;
            } else {
                chosen = oceanSink;
                isOceanCell = true;
            }

            const mx = Math.max(0, Math.min(mW - 1, Math.floor((chosen.x - startX) / cfg.MACRO_RES)));
            const mz = Math.max(0, Math.min(mH - 1, Math.floor((chosen.z - startZ) / cfg.MACRO_RES)));

            seeds.push({
                id: `${cx},${cz}`,
                cx,
                cz,
                wx: chosen.x,
                wz: chosen.z,
                mx,
                mz,
                isCoastal,
                isOceanCell,
            });
        }
    }

    return seeds;
}

// Flood-fills connected regions and merges any component fully enclosed by a single neighbor
function absorbEncapsulated(ownerGrid, w, h, maxPasses) {
    const total = w * h;
    const visited = new Uint8Array(total);
    const queue = new Int32Array(total);
    let totalAbsorbed = 0;

    for (let pass = 0; pass < maxPasses; pass++) {
        visited.fill(0);
        let absorbedThisPass = 0;

        for (let i = 0; i < total; i++) {
            if (visited[i] || ownerGrid[i] < 0) continue;

            const myOwner = ownerGrid[i];
            let head = 0;
            let tail = 0;
            queue[tail++] = i;
            visited[i] = 1;

            let hitsEdge = false;
            let neighbor = -1;
            let multiNeighbor = false;

            while (head < tail) {
                const curr = queue[head++];
                const cx = curr % w;
                const cy = (curr - cx) / w;

                if (cx === 0 || cx === w - 1 || cy === 0 || cy === h - 1) {
                    hitsEdge = true;
                }

                for (let d = 0; d < 4; d++) {
                    const nx = cx + DIRS_4[d][0];
                    const ny = cy + DIRS_4[d][1];
                    if (nx < 0 || nx >= w || ny < 0 || ny >= h) {
                        hitsEdge = true;
                        continue;
                    }

                    const nIdx = ny * w + nx;
                    const nOwner = ownerGrid[nIdx];
                    if (nOwner === myOwner) {
                        if (!visited[nIdx]) {
                            visited[nIdx] = 1;
                            queue[tail++] = nIdx;
                        }
                    } else if (nOwner >= 0) {
                        if (neighbor === -1) neighbor = nOwner;
                        else if (neighbor !== nOwner) multiNeighbor = true;
                    }
                }
            }

            if (!hitsEdge && !multiNeighbor && neighbor !== -1) {
                for (let k = 0; k < tail; k++) {
                    ownerGrid[queue[k]] = neighbor;
                }
                absorbedThisPass++;
            }
        }

        totalAbsorbed += absorbedThisPass;
        if (absorbedThisPass === 0) break;
    }

    return totalAbsorbed;
}

// Main single-tile generation pipeline (macro Dijkstra -> enclave cleanup -> banded fine refinement)
export async function generateBasinTile(tx, tz, sampler, seed, overrides = {}, onProgress = null) {
    const t0 = performance.now();
    const cfg = { ...BASIN_CONFIG, ...overrides };
    const seaLevel = sampler.seaLevel ?? cfg.SEA_LEVEL_FALLBACK;
    const worldSeed = BigInt(seed);

    const C = cfg.CELL_SIZE;
    const M = cfg.MACRO_RES;
    const F = cfg.FINE_RES;

    // Core tile bounds and expanded halo bounds
    const coreMinC = tx * cfg.TILE_CELLS;
    const coreMaxC = coreMinC + cfg.TILE_CELLS - 1;
    const coreMinR = tz * cfg.TILE_CELLS;
    const coreMaxR = coreMinR + cfg.TILE_CELLS - 1;

    const minC = coreMinC - cfg.HALO_CELLS;
    const maxC = coreMaxC + cfg.HALO_CELLS;
    const minR = coreMinR - cfg.HALO_CELLS;
    const maxR = coreMaxR + cfg.HALO_CELLS;

    const startX = minC * C;
    const startZ = minR * C;
    const endX = (maxC + 1) * C;
    const endZ = (maxR + 1) * C;

    const mW = Math.round((endX - startX) / M);
    const mH = Math.round((endZ - startZ) / M);

    // Stage 1a: sample coarse elevation grid
    if (onProgress) onProgress(`Tile (${tx}, ${tz}): sampling macro terrain...`);
    const macroH = new Float32Array(mW * mH);

    for (let y = 0; y < mH; y++) {
        const wz = startZ + (y + 0.5) * M;
        const row = y * mW;
        for (let x = 0; x < mW; x++) {
            macroH[row + x] = sampler.getHeight(startX + (x + 0.5) * M, wz);
        }
        if (cfg.YIELD_EVERY_ROWS > 0 && (y + 1) % cfg.YIELD_EVERY_ROWS === 0) {
            await yieldToBrowser();
        }
    }

    // Stage 1b: build cost surface and place seeds
    const { cost: macroCost, meanGrid: macroMean } = buildCostField(macroH, mW, mH, seaLevel, cfg);

    if (onProgress) onProgress(`Tile (${tx}, ${tz}): placing seeds...`);
    const seeds = placeSeeds({ minC, maxC, minR, maxR }, startX, startZ, mW, mH, worldSeed, seaLevel, sampler, cfg);

    // Stage 1c: multi-source 8-way Dijkstra at macro resolution
    if (onProgress) onProgress(`Tile (${tx}, ${tz}): expanding basins...`);
    const macroOwner = new Int32Array(mW * mH).fill(-1);
    const macroDist = new Float32Array(mW * mH).fill(Infinity);
    const heap = new MinHeap();

    for (let i = 0; i < seeds.length; i++) {
        const idx = seeds[i].mz * mW + seeds[i].mx;
        if (macroDist[idx] > 0 || (macroDist[idx] === 0 && seeds[i].id < seeds[macroOwner[idx]].id)) {
            macroOwner[idx] = i;
            macroDist[idx] = 0;
            heap.push(idx, 0);
        }
    }

    let steps = 0;
    while (!heap.isEmpty) {
        const currCost = heap.peekPriority();
        const currIdx = heap.pop();
        if (currCost > macroDist[currIdx]) continue;

        const currOwner = macroOwner[currIdx];
        const cx = currIdx % mW;
        const cz = (currIdx - cx) / mW;

        for (let d = 0; d < 8; d++) {
            const nx = cx + DIRS_8[d][0];
            const nz = cz + DIRS_8[d][1];
            if (nx < 0 || nx >= mW || nz < 0 || nz >= mH) continue;

            const nIdx = nz * mW + nx;
            const nextCost = currCost + DIRS_8[d][2] * macroCost[nIdx];

            if (nextCost < macroDist[nIdx]) {
                macroDist[nIdx] = nextCost;
                macroOwner[nIdx] = currOwner;
                heap.push(nIdx, nextCost);
            } else if (nextCost === macroDist[nIdx]) {
                // Deterministic tie-breaker using absolute cell IDs
                if (seeds[currOwner].id < seeds[macroOwner[nIdx]].id) {
                    macroOwner[nIdx] = currOwner;
                }
            }
        }

        if (cfg.YIELD_EVERY_STEPS > 0 && ++steps % cfg.YIELD_EVERY_STEPS === 0) {
            await yieldToBrowser();
        }
    }

    let absorbedCount = 0;
    if (cfg.ABSORB_ENCAPSULATED) {
        absorbedCount += absorbEncapsulated(macroOwner, mW, mH, cfg.MAX_ABSORB_PASSES);
    }

    // Stage 2: refine only the border band at fine resolution (with 1-macro-cell overlap past the core)
    if (onProgress) onProgress(`Tile (${tx}, ${tz}): refining borders...`);
    const coreStartX = coreMinC * C;
    const coreStartZ = coreMinR * C;
    const coreEndX = (coreMaxC + 1) * C;
    const coreEndZ = (coreMaxR + 1) * C;

    const padBlocks = M;
    const bandStartX = coreStartX - padBlocks;
    const bandStartZ = coreStartZ - padBlocks;
    const bandEndX = coreEndX + padBlocks;
    const bandEndZ = coreEndZ + padBlocks;

    const fW = Math.round((bandEndX - bandStartX) / F);
    const fH = Math.round((bandEndZ - bandStartZ) / F);
    const ratio = Math.max(1, Math.round(M / F));

    const macroOffX = Math.round((bandStartX - startX) / M);
    const macroOffZ = Math.round((bandStartZ - startZ) / M);
    const bandMacroW = Math.round((bandEndX - bandStartX) / M);
    const bandMacroH = Math.round((bandEndZ - bandStartZ) / M);

    // Flag macro pixels that border a different basin
    const isBorderMacro = new Uint8Array(bandMacroW * bandMacroH);
    for (let bz = 0; bz < bandMacroH; bz++) {
        const mz = macroOffZ + bz;
        for (let bx = 0; bx < bandMacroW; bx++) {
            const mx = macroOffX + bx;
            const owner = macroOwner[mz * mW + mx];
            for (let d = 0; d < 8; d++) {
                const nmx = mx + DIRS_8[d][0];
                const nmz = mz + DIRS_8[d][1];
                if (nmx >= 0 && nmx < mW && nmz >= 0 && nmz < mH && macroOwner[nmz * mW + nmx] !== owner) {
                    isBorderMacro[bz * bandMacroW + bx] = 1;
                    break;
                }
            }
        }
    }

    // Sample fine elevation only inside the flagged border band
    const fineOwner = new Int32Array(fW * fH).fill(-1);
    const fineDist = new Float32Array(fW * fH).fill(Infinity);
    const fineH = new Float32Array(fW * fH);
    const inBand = new Uint8Array(fW * fH);
    const fineHeap = new MinHeap();
    let fineSamples = 0;

    for (let fy = 0; fy < fH; fy++) {
        const bz = Math.floor(fy / ratio);
        const mz = macroOffZ + bz;
        const wz = bandStartZ + (fy + 0.5) * F;

        for (let fx = 0; fx < fW; fx++) {
            const bx = Math.floor(fx / ratio);
            const mx = macroOffX + bx;
            const idx = fy * fW + fx;

            if (isBorderMacro[bz * bandMacroW + bx] === 0) {
                fineOwner[idx] = macroOwner[mz * mW + mx];
                fineDist[idx] = 0;
            } else {
                inBand[idx] = 1;
                fineH[idx] = sampler.getHeight(bandStartX + (fx + 0.5) * F, wz);
                fineSamples++;
            }
        }

        if (cfg.YIELD_EVERY_ROWS > 0 && (fy + 1) % (cfg.YIELD_EVERY_ROWS * 2) === 0) {
            await yieldToBrowser();
        }
    }

    // Seed the fine frontier from locked interior pixels touching the unlocked band
    for (let fy = 0; fy < fH; fy++) {
        for (let fx = 0; fx < fW; fx++) {
            const idx = fy * fW + fx;
            if (inBand[idx] || fineOwner[idx] === -1) continue;

            for (let d = 0; d < 8; d++) {
                const nx = fx + DIRS_8[d][0];
                const nz = fy + DIRS_8[d][1];
                if (nx >= 0 && nx < fW && nz >= 0 && nz < fH && inBand[nz * fW + nx]) {
                    fineHeap.push(idx, 0);
                    break;
                }
            }
        }
    }

    // Local 8way Dijkstra inside the border band
    let fineSteps = 0;
    while (!fineHeap.isEmpty) {
        const currCost = fineHeap.peekPriority();
        const currIdx = fineHeap.pop();
        if (currCost > fineDist[currIdx]) continue;

        const currOwner = fineOwner[currIdx];
        const fx = currIdx % fW;
        const fy = (currIdx - fx) / fW;

        for (let d = 0; d < 8; d++) {
            const nx = fx + DIRS_8[d][0];
            const ny = fy + DIRS_8[d][1];
            if (nx < 0 || nx >= fW || ny < 0 || ny >= fH) continue;

            const nIdx = ny * fW + nx;
            if (!inBand[nIdx]) continue;

            const gx = macroOffX + (nx + 0.5) / ratio - 0.5;
            const gz = macroOffZ + (ny + 0.5) / ratio - 0.5;
            const meanH = sampleBilinear(macroMean, mW, mH, gx, gz);
            const mult = getTerrainCost(fineH[nIdx], meanH, seaLevel, cfg);
            const nextCost = currCost + DIRS_8[d][2] * mult;

            if (nextCost < fineDist[nIdx]) {
                fineDist[nIdx] = nextCost;
                fineOwner[nIdx] = currOwner;
                fineHeap.push(nIdx, nextCost);
            } else if (nextCost === fineDist[nIdx]) {
                if (seeds[currOwner].id < seeds[fineOwner[nIdx]].id) {
                    fineOwner[nIdx] = currOwner;
                }
            }
        }

        if (cfg.YIELD_EVERY_STEPS > 0 && ++fineSteps % cfg.YIELD_EVERY_STEPS === 0) {
            await yieldToBrowser();
        }
    }

    if (cfg.ABSORB_ENCAPSULATED) {
        absorbedCount += absorbEncapsulated(fineOwner, fW, fH, cfg.MAX_ABSORB_PASSES);
    }

    // Crop back to the core tile and pack into a 1-byte palette grid
    const coreW = Math.round((coreEndX - coreStartX) / F);
    const coreH = Math.round((coreEndZ - coreStartZ) / F);
    const padFine = Math.round(padBlocks / F);

    const data = new Uint8Array(coreW * coreH);
    const palette = [];
    const seedToPalette = new Int32Array(seeds.length).fill(-1);

    for (let cy = 0; cy < coreH; cy++) {
        const fy = cy + padFine;
        for (let cx = 0; cx < coreW; cx++) {
            const fx = cx + padFine;
            let sIdx = fineOwner[fy * fW + fx];
            if (sIdx < 0) {
                const mx = macroOffX + Math.floor(fx / ratio);
                const mz = macroOffZ + Math.floor(fy / ratio);
                sIdx = Math.max(0, macroOwner[mz * mW + mx]);
            }

            let pIdx = seedToPalette[sIdx];
            if (pIdx === -1) {
                pIdx = palette.length;
                seedToPalette[sIdx] = pIdx;
                const s = seeds[sIdx];
                palette.push({
                    id: s.id,
                    cx: s.cx,
                    cz: s.cz,
                    wx: s.wx,
                    wz: s.wz,
                    isCoastal: s.isCoastal,
                    isOceanCell: s.isOceanCell,
                });
            }
            data[cy * coreW + cx] = pIdx;
        }
    }

    if (onProgress) onProgress("");

    return {
        tx,
        tz,
        startX: coreStartX,
        startZ: coreStartZ,
        endX: coreEndX,
        endZ: coreEndZ,
        fineRes: F,
        width: coreW,
        height: coreH,
        data,
        palette,
        stats: {
            timeMs: performance.now() - t0,
            macroSamples: mW * mH,
            fineSamples,
            bandRatio: fineSamples / (fW * fH),
            absorbedCount,
        },
    };
}

// Tile cache, O(1) point lookup, and cross-tile basin stitching
export class BasinTileManager {
    constructor(overrides = {}) {
        this.tiles = new Map();
        this.config = { ...BASIN_CONFIG, ...overrides };
    }

    get tileWorldSize() {
        return this.config.TILE_CELLS * this.config.CELL_SIZE;
    }

    worldToTile(wx, wz) {
        const size = this.tileWorldSize;
        return { tx: Math.floor(wx / size), tz: Math.floor(wz / size) };
    }

    clear() {
        this.tiles.clear();
    }

    getTile(tx, tz) {
        return this.tiles.get(`${tx},${tz}`);
    }

    async getOrGenerateTile(tx, tz, sampler, seed, onProgress = null) {
        const key = `${tx},${tz}`;
        const cached = this.tiles.get(key);
        if (cached) return cached;

        const tile = await generateBasinTile(tx, tz, sampler, seed, this.config, onProgress);
        this.tiles.set(key, tile);
        return tile;
    }

    getBasinAt(wx, wz) {
        const { tx, tz } = this.worldToTile(wx, wz);
        const tile = this.getTile(tx, tz);
        if (!tile) return null;

        const lx = Math.floor((wx - tile.startX) / tile.fineRes);
        const lz = Math.floor((wz - tile.startZ) / tile.fineRes);
        if (lx < 0 || lx >= tile.width || lz < 0 || lz >= tile.height) return null;

        return tile.palette[tile.data[lz * tile.width + lx]] ?? null;
    }

    // Walks across tile borders whenever a basin touches a seam and builds one combined mask
    async stitchBasin(basinId, startTx, startTz, sampler, seed, onProgress = null) {
        const visited = new Set();
        const queue = [{ tx: startTx, tz: startTz }];
        const parts = [];
        let meta = null;

        while (queue.length > 0 && visited.size < this.config.STITCH_MAX_TILES) {
            const { tx, tz } = queue.shift();
            const key = `${tx},${tz}`;
            if (visited.has(key)) continue;
            visited.add(key);

            const tile = await this.getOrGenerateTile(tx, tz, sampler, seed, onProgress);
            const pIdx = tile.palette.findIndex((p) => p.id === basinId);
            if (pIdx === -1) continue;

            meta = tile.palette[pIdx];
            parts.push({ tile, pIdx });

            let touchN = false, touchS = false, touchW = false, touchE = false;
            const { width: w, height: h, data } = tile;

            for (let x = 0; x < w; x++) {
                if (data[x] === pIdx) touchN = true;
                if (data[(h - 1) * w + x] === pIdx) touchS = true;
            }
            for (let y = 0; y < h; y++) {
                if (data[y * w] === pIdx) touchW = true;
                if (data[y * w + (w - 1)] === pIdx) touchE = true;
            }

            if (touchN) queue.push({ tx, tz: tz - 1 });
            if (touchS) queue.push({ tx, tz: tz + 1 });
            if (touchW) queue.push({ tx: tx - 1, tz });
            if (touchE) queue.push({ tx: tx + 1, tz });
            if (touchN && touchW) queue.push({ tx: tx - 1, tz: tz - 1 });
            if (touchN && touchE) queue.push({ tx: tx + 1, tz: tz - 1 });
            if (touchS && touchW) queue.push({ tx: tx - 1, tz: tz + 1 });
            if (touchS && touchE) queue.push({ tx: tx + 1, tz: tz + 1 });
        }

        if (!meta || parts.length === 0) return null;

        const res = parts[0].tile.fineRes;
        let minX = Infinity, maxX = -Infinity, minZ = Infinity, maxZ = -Infinity;

        for (const { tile, pIdx } of parts) {
            const { width: w, height: h, data } = tile;
            for (let y = 0; y < h; y++) {
                for (let x = 0; x < w; x++) {
                    if (data[y * w + x] !== pIdx) continue;
                    const wx = tile.startX + x * res;
                    const wz = tile.startZ + y * res;
                    if (wx < minX) minX = wx;
                    if (wx + res > maxX) maxX = wx + res;
                    if (wz < minZ) minZ = wz;
                    if (wz + res > maxZ) maxZ = wz + res;
                }
            }
        }

        if (!isFinite(minX)) return null;

        const width = Math.round((maxX - minX) / res);
        const height = Math.round((maxZ - minZ) / res);
        const mask = new Uint8Array(width * height);

        for (const { tile, pIdx } of parts) {
            const { width: tw, height: th, data } = tile;
            for (let y = 0; y < th; y++) {
                const oy = Math.round((tile.startZ + y * res - minZ) / res);
                if (oy < 0 || oy >= height) continue;
                for (let x = 0; x < tw; x++) {
                    if (data[y * tw + x] !== pIdx) continue;
                    const ox = Math.round((tile.startX + x * res - minX) / res);
                    if (ox >= 0 && ox < width) {
                        mask[oy * width + ox] = 1;
                    }
                }
            }
        }

        return {
            basinId,
            meta,
            minX,
            minZ,
            width,
            height,
            res,
            mask,
            tileCount: parts.length,
        };
    }
}