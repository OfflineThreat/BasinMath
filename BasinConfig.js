/**
 * Basin Generation Config
 *
 * Central tuning file for the tiled hydrological basin generator.
 * Adjust tiling scale, terrain/ocean traversal costs, seed placement,
 * and post-processing cleanup here without touching the core algorithm.
 */

export const BASIN_CONFIG = {
    //Grid & Tiling
    CELL_SIZE: 4096,           // Width/height of one Voronoi seed cell in blocks
    TILE_CELLS: 4,             // Core cells per fixed tile side (4 = 16,384 x 16,384 blocks)
    HALO_CELLS: 2,             // Extra cells sampled around each tile so edges stitch cleanly
    MACRO_RES: 128,            // Stage 1 coarse flood-fill resolution in blocks
    FINE_RES: 32,              // Stage 2 border refinement resolution in blocks
    STITCH_MAX_TILES: 9,       // Safety cap on how many neighboring tiles a single basin stitch can load

    //Mountain & Elevation Cost
    SEA_LEVEL_FALLBACK: 63,    // Used if the terrain sampler does not provide seaLevel
    MOUNTAIN_PENALTY: 120,     // Base cost multiplier for mountain terrain
    HEIGHT_EXPONENT: 3.2,      // Curve steepness; higher values pull borders tighter onto high peaks
    ELEVATION_SCALE: 150,      // Blocks above sea level that normalize to 1.0
    PROMINENCE_SCALE: 65,      // Height above local surroundings that normalizes to 1.0
    ELEVATION_WEIGHT: 0.65,    // Weight of raw elevation vs local prominence
    PROMINENCE_WEIGHT: 0.35,   // Weight of local prominence vs raw elevation
    PEAK_BOOST_SCALE: 0.85,    // Helps sharp, lower ridges still register as divides
    PEAK_BOOST_BLEND: 0.25,    // How much the prominence peak boost blends into the score
    MAX_RIDGE_SCORE: 1.4,      // Soft cap on the combined ridge score before applying HEIGHT_EXPONENT

    //Multi-Scale Prominence Windows
    LOCAL_MEAN_RADIUS: 512,    // Small neighborhood radius in blocks (catches sharp ridges)
    MASSIF_MEAN_RADIUS: 1280,  // Wide neighborhood radius in blocks (catches broad mountain spines)
    LOCAL_MEAN_WEIGHT: 0.55,   // Blend weight for small radius (remainder goes to wide radius)

    //Ocean Costs
    OCEAN_PENALTY: 8.0,        // Extra traversal cost for crossing open water
    SHALLOW_DEPTH: 4,          // Water depth (blocks) for the initial shoreline cost ramp
    DEEP_DEPTH: 24,            // Water depth (blocks) for the full open-ocean cost ramp
    SHALLOW_WEIGHT: 0.75,      // Share of OCEAN_PENALTY applied by SHALLOW_DEPTH

    //Seed Placement
    SEED_PROBE_GRID: 5,        // Stratified N x N probe points per cell (5 = 25 samples)
    SEED_JITTER_MARGIN: 0.15,  // Keeps random probe jitter away from sub-cell edges (0 to 0.5)
    COAST_ELEV_PENALTY: 18,    // Penalty per block above sea level when picking a coastal anchor pair
    COAST_BISECT_STEPS: 12,    // Binary search steps used to snap coastal seeds onto the shoreline

    //Cleanup & Runtime
    ABSORB_ENCAPSULATED: true, // Merge any mini-basin completely surrounded by one neighbor
    MAX_ABSORB_PASSES: 8,      // Max passes for resolving nested encapsulated basins
    YIELD_EVERY_ROWS: 32,      // Event-loop yield interval during terrain sampling (0 to disable)
    YIELD_EVERY_STEPS: 25000,  // Event-loop yield interval during Dijkstra loops (0 to disable)
};