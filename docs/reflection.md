# Polarized reflection with STOKES tables

> **Experimental.** The disc, cone, bowl, and torus models are subject to
> change as their APIs and numerical behavior are validated against XSPEC.

These additive models predict I, Q, and U from a common reflection model.
The constructor uses the Stokes tag on each IXPE dataset to select its
component. Use the additive-model form of `build_ixpe_problem` to fit the
shared reflection parameters and detector cross-normalizations.

## Get the model tables

Install the model data using HEASARC's `ftgetmodeldata` or extract the
author's archive for the geometry you want. Pass the directory containing
the files. The loaders also check its `tables/` subdirectory. Without a
path, they look in `MDATADIR` and the standard model-data path relative to
`HEADAS`. [HEASARC model data installation](https://heasarc.gsfc.nasa.gov/docs/software/xspec/modeldata.html)

| Geometry | Loader | Model | Table archive |
| --- | --- | --- | --- |
| Distant disc | `load_stdisc_tables` | `STDisc` | [Disc tables](https://doi.org/10.6084/m9.figshare.23576508) |
| Double cone | `load_stcone_tables` | `STCone` | [Cone tables](https://doi.org/10.6084/m9.figshare.32287641) |
| Double bowl | `load_stbowl_tables` | `STBowl` | [Bowl tables](https://doi.org/10.6084/m9.figshare.32287653) |
| Torus | `load_sttorus_tables` | `STTorus` | [Torus tables](https://doi.org/10.6084/m9.figshare.32287626) and [visibility files](https://github.com/jpodgorny/stokes_torus#required-files) |

### Disc files

`STDisc` models distant, nearly neutral disc reflection. The loader uses
three incident-polarization basis tables.

- `stokes-neutral-iso-UNPOL-disc.fits`
- `stokes-neutral-iso-VRPOL-disc.fits`
- `stokes-neutral-iso-45DEG-disc.fits`

### Cone, bowl, and torus files

The default cone files are `stokes-n-iso-UNPOL-cone.fits`,
`stokes-n-iso-VRPOL-cone.fits`, and `stokes-n-iso-45DEG-cone.fits`.
Replace `cone` with `bowl`, `torus`, or `ctorus` for the other
geometries. Torus models also require a visibility file.

| Loader option | File selection |
| --- | --- |
| `ionization=:neutral` (default) | `stokes-n-*` |
| `ionization=:partial` | `stokes-xi-*` with `-beta2.fits` by default. Set `beta=-2`, `2`, or `6` to choose a fixed ionization profile. |
| `ionization=:fully_ionized` | `stokes-i-*` |
| `illumination=:isotropic` (default) | The three `iso-UNPOL`, `iso-VRPOL`, and `iso-45DEG` bases |
| `illumination=:slab` | The corresponding single `slab` table |
| Torus `shape=:elliptical` (default) | `torus` FITS tables and `visibility_line.txt` |
| Torus `shape=:circular` | `ctorus` FITS tables and `visibility_line_c.txt` |

When a file is missing, the loader reports the filenames for the selected
options. Record the table version or file checksums when comparing fits
across installations.

## Fit disc reflection with `STDisc`

Load the tables once and reuse them for each Stokes component and
detector in `spectra`. The examples below use loaded I, Q, U triplets.
[Fitting IXPE spectra](ixpe-fitting.md)

```julia
using SpectralFitting, XRayPolarimetry

disc_tables = load_stdisc_tables("/path/to/modelData")
disc(data) = STDisc(disc_tables, data;
    K=FitParam(1.0),
    polarization_fraction=FitParam(0.1; upper_limit=1.0))
problem = build_ixpe_problem(spectra, disc)
result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())
```

The `polarization_fraction` and `polarization_angle` describe the
illuminating source. `position_angle` rotates the modeled Q and U into the
observer's frame and is frozen by default. Angles are in degrees.
[XSPEC stdisc](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/node271.html)

## Fit cone, bowl, or torus reflection

For example, fit a partially ionized cone and include the direct primary
when the geometry permits it.

```julia
cone_tables = load_stcone_tables("/path/to/modelData"; ionization=:partial, beta=2)
cone(data) = STCone(cone_tables, data;
    opening=FitParam(60.0; lower_limit=5.0, upper_limit=89.0),
    polarization_fraction=FitParam(0.1; upper_limit=1.0),
    include_primary=true)
problem = build_ixpe_problem(spectra, cone)
result = fit(problem, LevenbergMarquadt(); stat=ChiSquared())
```

Use `opening` for the half-opening angle in degrees for a cone or bowl.
For a torus, it is the XSPEC `trTheta` coordinate from zero to one.
`rho` corresponds to `rhorhoin` and is frozen at `-1` for a circular torus.
`include_primary=true` adds the direct continuum for an unobscured line
of sight.

Choose `xi0` within the regime of the loaded tables. Use `xi0 ≥ 5`
for partial ionization, `0 < xi0 < 5` for neutral, and `xi0 < 0` for
fully ionized. With the neutral or fully ionized tables, `xi0` is fixed
by default because it scales the same flux as `K`. Slab tables require
a frozen `polarization_fraction=-1` and a frozen `polarization_angle`.
The constructor sets those defaults for you.
[XSPEC cone](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/node270.html) · [XSPEC bowl](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/node269.html) · [XSPEC torus](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/node272.html)
