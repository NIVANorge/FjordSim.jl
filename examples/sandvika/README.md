# Sandvika

Facts about the data `sandvika.jl` uses.

## Open boundary

The hourly NorKyst-800m collection on thredds.met.no (`fou-hi/norkyst800m-1h`) has no file for
these 12 days of the run:

| Year | Missing days |
|---|---|
| 2024 | 29 Feb, 1 May, 12 May, 20 Jul, 22 Dec |
| 2025 | 7 Jan, 11 Apr, 14 May, 28–29 May, 13 Jun, 15 Jun |

`prepare_boundary_data` fills each gap linearly in time between the hours on either side, so on
these days the open edges have no tide.

## Rivers

Sandvikselva is the only river in the box with a mean discharge of 0.5 m³/s or more. Its gauge,
Bjørnegårdssvingen (`8.2.0`), reads below 0 °C on 19 days of the run, down to −2.9 °C;
`add_rivers` raises every river temperature below 0 °C to 0 °C.
