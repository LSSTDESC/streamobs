# Roman HLWAS Survey Files

This page is the **data sheet** for the real-footprint Roman High Latitude Wide Area
Survey (HLWAS) releases: `hlwas_wide`, `hlwas_medium`, `hlwas_all`, and the
hypothetical `hlwas_all_fullf106`. All four reuse the DC2-derived selection-function
tables ({doc}`roman_dc2`); the only release-specific products are the magnitude-limit
maps. These are exposure-time-calculator (ETC) depth maps from Ferguson et al. (2027,
in prep.), shifted into the truth-anchored `MAG_AUTO` convention of the DC2 tables (see
*Depth recipe* below). They supersede the earlier exposure-scaled quasi-depth maps
("Option B", `depth = 26.375 + 1.25 log10(t/770 s)`, medians 26.28--26.29), which were
about 0.3 mag deeper; `scripts/roman/build_hlwas_maglim_maps.py` is kept only for
reference.

## Survey tiers and releases

The HLWAS comprises four nested tiers (wide, medium, deep, ultra-deep). Medians are over
valid pixels (medium zodiacal level, nside 128, truth-anchored convention); the
PSF-optimal value is the same map before the convention shift.

| Release | Bands | F158 median (AB) | F158 PSF-optimal | F106 median (AB) | Area (nside 128) |
|---|---|---|---|---|---|
| `hlwas_wide`   | F158 | 25.936 | 26.24 | -- | 3,513 deg² |
| `hlwas_medium` | F106, F158 | 26.064 | 26.36 | 26.083 | 2,978 deg² |
| `hlwas_all`    | F106, F158 | 25.978 | 26.28 | 26.083 (medium tier only, 2,978 deg²) | 6,032 deg² |
| `hlwas_all_fullf106` | F106, F158 | 25.978 | -- | 26.016 | 6,032 deg² |

- `hlwas_wide`: F158 only. Zodiacal low/high medians 25.970 / 25.890.
- `hlwas_medium`: F106 is newly added relative to the earlier maps.
- `hlwas_all`: all tiers stacked. F106 is planned only in the medium tier, so the F106
  map covers only the medium part of the footprint (2,978 deg²) and must not be
  queried elsewhere. Zodiacal low/high shift the F158 median by +0.03 / -0.05 mag.
- `hlwas_all_fullf106` (`config/surveys/roman_hlwas_all_fullf106.yaml`): a
  **hypothetical** configuration with F106 over the whole footprint, using the F158
  exposure pattern. F106 is not actually planned in the wide tier. This is the
  configuration used for the Roman-alone channel of Ferguson et al. (2027). It ships
  covered-fraction maps for both bands.

The PSF-optimal F158 medians agree with the
[STScI community-defined HLWAS median 5σ point-source depths](https://roman-docs.stsci.edu/roman-community-defined-surveys/high-latitude-wide-area-survey)
(F158 26.2 wide, 26.4 medium) within 0.05 mag.

## Depth recipe

The maps are built in steps 1--3 outside streamobs (Ferguson et al. pipeline), and steps
4--5 by `scripts/roman/build_hlis_etc_maglim_maps.py`:

1. **Exact exposure counts** per nside-16384 pixel from the HLWAS pointing list and the
   detector footprints (pysiaf). The roman_notebooks `.hsp` exposure maps use an
   inclusive HEALPix query that over-counts exposures at tier edges (~0.14 mag too
   deep), so they are now used only for the tier footprints.
2. **PSF-optimal 5σ point-source depth** per exposure from Pandeia (S/N² = sᵀC⁻¹s), with
   the local zodiacal background from zodipy; exposures are coadded in quadrature in S/N.
3. **Degrade to nside 128** by averaging the limiting flux over covered sub-pixels.
4. **Convention shift** into the DC2 `MAG_AUTO` truth-anchored convention (next section).
5. **Split by tier** using the footprints of the roman_notebooks exposure maps, and write
   the maps.

Validation: the PSF-optimal maps reproduce the HLIS depth--exposure relation of
Anbajagane et al. (2026, their Fig. 11) to within 0.18 mag (0.10 mag deeper on average).

### Convention shift

The DC2 depth map is truth-anchored on SExtractor `MAG_AUTO`, which is shallower than
PSF-optimal photometry. Point-source injections into romanisim images measured with
SExtractor give `MAG_AUTO` shallower than PSF-optimal by 0.16--0.38 mag in F158 and
0.39--0.57 mag in F106. The adopted shifts are **F158 -0.30 mag** and **F106 -0.50 mag**,
so the maps land on the DC2-relative $\Delta m$ convention the shared tables require.
The DC2 depth map itself is unchanged (F158 median 26.372 at nside 128).

### Zodiacal variants

Each band ships three maps: `zodi_low`, `zodi_medium`, `zodi_high`, corresponding to the
median (medium) and the 10th/90th percentiles (low/high) of the zodiacal background over
the days a position is observable. The configs use **medium**.

## Files

Per release, in `data/surveys/roman_hlwas_<tier>/` (gitignored):

| File | Description |
|---|---|
| `roman_hlwas_<tier>_maglim_<band>_etc_zodi_{low,medium,high}_nside128.fits.gz` | Magnitude-limit map per band and zodiacal level (nside 128, RING) |
| `roman_hlwas_<tier>_coverfrac_f158_nside128.fits.gz` | Covered fraction of each nside-128 pixel (not consumed by streamobs; useful to flag thinly covered pixels near tier edges) |

`hlwas_all_fullf106` also ships the F106 covered-fraction map.

## Selection-function tables

The completeness and photo-error tables are **identical** to `roman_dc2` and live
under `data/surveys/roman_dc2/`; they are symlinked into each tier's data
directory so the loader finds them at the default path:

| File | Description |
|---|---|
| `roman_stellar_efficiency_cutf158.csv` | F158 detection + classification efficiency vs delta_mag |
| `roman_photoerror_f158_catalog.csv` | Median reported magerr vs delta_mag (S/N cut) |
| `roman_photoerror_f158.csv` | Truth-based scatter of (obs − true) vs delta_mag (noise draw) |

See {doc}`roman_dc2` for these products and {doc}`selection_function_methodology` for
how they are derived.

## Configuration

Each release is a YAML in `config/surveys/`: `roman_hlwas_wide.yaml`,
`roman_hlwas_medium.yaml`, `roman_hlwas_all.yaml`, `roman_hlwas_all_fullf106.yaml`
(releases `hlwas_wide`, `hlwas_medium`, `hlwas_all`, `hlwas_all_fullf106`). Maps
referenced are the medium-zodi ones. F184 is excluded per the DC2 documentation;
extinction coefficients and the saturation threshold are copied from `roman_dc2.yaml`.

The column namespace per release is `{name}_{release}`, e.g. `roman_hlwas_wide`,
`roman_hlwas_all_fullf106`.

## Using the surveys in streamobs

```python
from streamobs.surveys import Survey

survey_wide = Survey.load('roman', release='hlwas_wide')
maglim = survey_wide.get_maglim('F158', pixel=123456)
eff    = survey_wide.get_completeness('F158', mag=25.0, maglim=maglim)
err    = survey_wide.get_photo_error('F158', magnitude=25.0, maglim=maglim)
```

## Regenerating the maps

```bash
conda activate streamobs
python scripts/roman/build_hlis_etc_maglim_maps.py \
    --psf-dir <pipeline_v1/artifacts> \
    --aux-dir <roman_notebooks>/notebooks/footprint_visualization/aux_data
```

`--psf-dir` holds the nside-128 PSF-optimal maps from the Ferguson et al. pipeline;
`--aux-dir` holds the roman_notebooks `.hsp` exposure maps (used for tier footprints).
See the script docstring for details.

## Caveats

- The ETC and exact-exposure-count steps (1--2 above) live outside streamobs, in the
  Ferguson et al. (2027) pipeline; this repository only applies the convention shift,
  tier split and writing.
- The DC2-derived completeness/photo-error tables characterise the ~20 deg² DC2
  reference simulation; their use over thousands of deg² relies on the selection
  function depending on magnitude only through `delta_mag = mag − maglim`, i.e. an
  extrapolation in area.
- Deep and ultra-deep tier pixels in `hlwas_all` have local limits well beyond the DC2
  reference, where the DC2 selection function may be unreliable.
- F106 over the wide tier exists only in `hlwas_all_fullf106`, which is hypothetical
  (F106 is planned only in the medium tier).
- The `zodi_high` level clamps ~20% of F158 pixels at the edge of the background grid,
  so those maps are slightly too deep.
- The `-0.30` / `-0.50` mag convention shifts are medians of a range of measured offsets
  (0.16--0.38 and 0.39--0.57 mag), so the adopted convention carries a systematic uncertainty comparable to that range.
