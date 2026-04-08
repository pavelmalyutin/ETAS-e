Generates synthetic earthquake catalogs using the **ETAS model** (Epidemic Type Aftershock Sequence) with spatially variable seismicity parameters.

## Compilation

# Basic
g++ -O3 -std=c++17 -o syncat syncat.cpp

# With OpenMP (recommended)
g++ -O3 -fopenmp -std=c++17 -o syncat syncat.cpp


## Usage

./syncat [parameter_file] [output_file]
./syncat syncatpar.txt outcat.txt

## Parameter file (`syncatpar.txt`)

BLam           # Background rate (events/day)
bB             # b-value for background events
Mmax           # Maximum magnitude
Mc             # Completeness magnitude
mag_lt6.txt    # Spatial CDF table for M < 6
mag_geq6.txt   # Spatial CDF table for M ≥ 6
fault_az.txt   # Fault azimuth table
fault_az_as.txt
prod.txt       # Spatial productivity table
tstart tend    # Aftershock time window (days)
0              # Productivity model (0=Poisson, 1=exp)
b              # b-value for aftershocks
c              # Omori c parameter (days)
p              # Omori p exponent
dM             # Productivity magnitude offset
dAftMmax       # Max aftershock mag offset (mag + dAftMmax)
tmax           # Catalog duration (days)

## Spatial table formats

**Magnitude table** (`mag_lt6.txt`, `mag_geq6.txt`):

LON  LAT  b  F(M=4.0)  F(M=4.1) ... F(M=8.5)

Each row is one spatial node. `F` values are a cumulative distribution function over magnitudes.

**Productivity table** (`prod.txt`):

LON  LAT  lambda

**Fault azimuth table** (`fault_az.txt`):

LON  LAT  isotropic(0/1)  F(az=0)  F(az=20) ... F(az=160)

## Output format

Tab-separated file:

INDEX  YEAR     LON     LAT    DEPTH  MAG  GEN  PARENT
0      2050.00  160.45  55.12  12.0   5.8  0    -1
1      2050.01  160.47  55.13   8.0   4.2  1     0

| Column | Description |
|--------|-------------|
| INDEX  | Sequential event number (sorted by time) |
| YEAR   | Decimal year (epoch = 2050.0) |
| LON    | Longitude (degrees) |
| LAT    | Latitude (degrees) |
| DEPTH  | Hypocentre depth (km) |
| MAG    | Moment magnitude Mw |
| GEN    | ETAS generation (0 = background) |
| PARENT | Index of parent event (−1 for background) |

