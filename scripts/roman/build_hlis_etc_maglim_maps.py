"""
Build the Roman HLWAS (HLIS) depth maps from exposure-time-calculator depths.

Supersedes ``build_hlwas_maglim_maps.py`` (exposure-time scaling of the DC2
depth, Eq. 11 of the v1.0.0 tech note).  The depth maps are those of
Ferguson et al. (2027, in prep., "Chasing Ghosts"), built in three steps that
live outside streamobs (pipeline_v1 of that paper):

1. Exact exposure counts per nside-16384 pixel from the public pre-launch HLWAS
   pointing list (ROTAC 2025) and the detector footprints (pysiaf).  The
   roman_notebooks .hsp exposure maps use an inclusive HEALPix query and
   over-count exposures at tier edges (~0.14 mag too deep).
2. PSF-optimal 5-sigma point-source depth per exposure from Pandeia 2026.1
   ((S/N)^2 = s^T C^-1 s from Pandeia's per-pixel source rate and covariance),
   for the local zodiacal background from zodipy (Kelsall et al. 1998, scaled to
   Pandeia's reference backgrounds).  Three zodiacal levels: the median (medium)
   and the 10th/90th percentiles (low/high) over the days a position is
   observable.  Exposures are coadded in quadrature in S/N.
3. Degraded to nside 128 by averaging the limiting flux over covered sub-pixels.

This script takes those PSF-optimal nside-128 maps and

* shifts them to the convention of the DC2 selection tables: the DC2 depth map
  is truth-anchored on SExtractor MAG_AUTO, which is shallower than the
  PSF-optimal depth.  The offset was measured by injecting ~1200 point sources
  into romanisim (v0.16.1) images for three exposure patterns (including the
  HLWAS ones) and measuring them with SExtractor: MAG_AUTO is shallower by
  0.16-0.38 mag in F158 and 0.39-0.57 mag in F106.  Adopted shifts:
  F158 -0.30, F106 -0.50 mag;
* splits them by tier, using the footprint of the roman_notebooks exposure maps
  map_HLWAS-<tier>_F158.hsp (wide, medium) and the full map for 'all';
* writes, per tier, band and zodiacal level,
  data/surveys/roman_hlwas_<tier>/roman_hlwas_<tier>_maglim_<band>_etc_zodi_<zodi>_nside128.fits.gz
  plus the F158 covered-fraction map of each nside-128 pixel
  (roman_hlwas_<tier>_coverfrac_f158_nside128.fits.gz);
* writes the hypothetical full-footprint F106 maps (F106 imaging with the F158
  exposure pattern over the wide tier too, the configuration used for the
  Roman-alone channel of Ferguson et al.) to data/surveys/roman_hlwas_all_fullf106/.

F106 is planned only in the medium tier, so the physical releases carry F106
only where it is observed (medium, and the medium part of 'all').

Usage:
    python scripts/roman/build_hlis_etc_maglim_maps.py \
        --psf-dir  /path/to/pipeline_v1/artifacts \
        --aux-dir  /path/to/roman_notebooks/notebooks/footprint_visualization/aux_data
"""

import argparse
import hashlib
import os

import healpy as hp
import healsparse as hsp
import numpy as np

NSIDE = 128
OFFSET = {"F158": -0.30, "F106": -0.50}
ZODI = ("low", "medium", "high")
TIERS = ("wide", "medium", "all")
SHARED = ("roman_stellar_efficiency_cutf158.csv", "roman_galaxy_misclass_cutf158.csv",
          "roman_photoerror_f158.csv", "roman_photoerror_f158_catalog.csv",
          "roman_photoerror_f158_nocut.csv", "roman_photoerror_f158_catalog_nocut.csv")
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.normpath(os.path.join(HERE, "..", "..", "data", "surveys"))


def psf_name(band, zodi, full=False):
    v = "_fullhlwas" if full else ""
    return f"hlwas_all_maglim_{band.lower()}_etc_exactexp_psf{v}_zodi_{zodi}_nside{NSIDE}.fits.gz"


def read(path):
    m = np.asarray(hp.read_map(path), float)
    good = np.isfinite(m) & (m != hp.UNSEEN) & (m > 0)
    return m, good


def tier_mask(aux_dir, tier):
    if tier == "all":
        return None
    a = hsp.HealSparseMap.read(os.path.join(aux_dir, f"map_HLWAS-{tier}_F158.hsp"))
    a = a.generate_healpix_map(nside=NSIDE, nest=False).astype(float)
    return np.isfinite(a) & (a != hp.UNSEEN) & (a > 0)


def link_tables(rel):
    """symlink the DC2 selection-function tables into a release directory"""
    for f in SHARED:
        dst = os.path.join(DATA, rel, f)
        if os.path.lexists(dst):
            os.remove(dst)
        os.symlink(os.path.join("..", "roman_dc2", f), dst)


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def write(m, good, path, header):
    out = np.full(m.size, hp.UNSEEN)
    out[good] = m[good]
    os.makedirs(os.path.dirname(path), exist_ok=True)
    hp.write_map(path, out, overwrite=True, dtype=np.float32, extra_header=header)
    print(f"  {os.path.relpath(path, DATA)}  median {np.median(out[good]):.3f}  "
          f"area {good.sum() * hp.nside2pixarea(NSIDE, degrees=True):.0f} deg2")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--psf-dir", required=True, help="directory with the PSF-optimal nside-128 ETC maps")
    ap.add_argument("--aux-dir", required=True, help="roman_notebooks footprint_visualization/aux_data")
    a = ap.parse_args()

    masks = {t: tier_mask(a.aux_dir, t) for t in TIERS}
    for tier in TIERS:
        print(f"roman_hlwas_{tier}")
        rel = f"roman_hlwas_{tier}"
        bands = ("F158",) if tier == "wide" else ("F158", "F106")
        for band in bands:
            for zodi in ZODI:
                src = os.path.join(a.psf_dir, psf_name(band, zodi))
                m, good = read(src)
                if masks[tier] is not None:
                    good &= masks[tier]
                hdr = [("BAND", band), ("ZODI", zodi), ("CONVENT", "MAG_AUTO"),
                       ("OFFSET", OFFSET[band]), ("SRCMAP", os.path.basename(src)[:68]), ("SRCMD5", md5(src))]
                write(m + OFFSET[band], good, os.path.join(
                    DATA, rel, f"{rel}_maglim_{band.lower()}_etc_zodi_{zodi}_nside{NSIDE}.fits.gz"), hdr)
        cf, good = read(os.path.join(a.psf_dir, f"hlwas_all_f158_coverage_frac_nside{NSIDE}.fits.gz"))
        if masks[tier] is not None:
            good &= masks[tier]
        write(cf, good, os.path.join(DATA, rel, f"{rel}_coverfrac_f158_nside{NSIDE}.fits.gz"), [("CONTENT", "covered fraction")])
        link_tables(rel)

    print("roman_hlwas_all_fullf106 (hypothetical F106 over the whole footprint)")
    rel = "roman_hlwas_all_fullf106"
    for band in ("F158", "F106"):
        for zodi in ZODI:
            src = os.path.join(a.psf_dir, psf_name(band, zodi, full=(band == "F106")))
            m, good = read(src)
            hdr = [("BAND", band), ("ZODI", zodi), ("CONVENT", "MAG_AUTO"),
                   ("OFFSET", OFFSET[band]), ("SRCMAP", os.path.basename(src)[:68]), ("SRCMD5", md5(src))]
            write(m + OFFSET[band], good, os.path.join(
                DATA, rel, f"{rel}_maglim_{band.lower()}_etc_zodi_{zodi}_nside{NSIDE}.fits.gz"), hdr)
    for band, f in (("f158", "hlwas_all_f158_coverage_frac"), ("f106", "hlwas_all_f106_fullhlwas_coverage_frac")):
        cf, good = read(os.path.join(a.psf_dir, f"{f}_nside{NSIDE}.fits.gz"))
        write(cf, good, os.path.join(DATA, rel, f"{rel}_coverfrac_{band}_nside{NSIDE}.fits.gz"), [("CONTENT", "covered fraction")])
    link_tables(rel)


if __name__ == "__main__":
    main()
