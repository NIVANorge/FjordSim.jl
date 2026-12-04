# Known issues

This file holds the package's issues. A setup's are in its folder's own
`examples/<fjord>/KNOWN_ISSUES.md`.

## Design

`docs/dispatch-map.md` lists every supertype's hooks and which built-in types implement them. These
are the places where a new component still cannot plug in through dispatch alone.

- The longitude–latitude grid assumption is in no type. A grid config only promises `domain_grid`
  and `simulation_grid`, but `regrid_forcing`, `regrid_initial_state`, `regrid_boundary_data`,
  `place_rivers` and the prepared files' layout (`src/Regridding.jl`) read the target grid's
  coordinates with `λnodes`/`φnodes`. A rectilinear or single-column grid config therefore loads
  and then fails inside the regridding. The fix is either a method of those work functions per grid
  kind, or a grid-config hook returning each point's longitude and latitude.
- Validation's station-writer contract is not hooks. `station_output` opts a writer in, but
  `score_run` (`model_series` in `src/Validation/Validation.jl`) then reads the writer's
  `variables`, `stations` and `output_file` fields and expects one file per station, named by
  `station_tag`. A writer that stores its stations another way, such as `SectionWriter` with many
  profiles in one file, is not scored.

## Performance

- The GPU is latency-bound, not saturated. On an NVIDIA L4, a Float32 run of a 538 × 900 × 51
  Oslofjorden grid (`oslofjorden_refined.jl`) keeps its SMs (streaming multiprocessors) busy 94 % of
  the time, but at 34 % warp occupancy, with the FP32 pipes active 3 % of the time and DRAM 29 %
  (DCGM profiling counters). Each SM holds too few threads to hide memory and instruction latency.
  Likely causes are register-heavy kernels (WENO advection, CATKE), which cap occupancy, and stray
  Float64 arithmetic, which runs at 1/64 rate on an L4 and DCGM cannot count there. Which kernels take
  the time, and why they stall, needs a per-kernel profile (Nsight Compute) of a short run.
