"""Prepare the SDSS galaxy spectrum matrix (3800-4200 A) from raw/spec4000.npz.

Filters to unmasked galaxy spectra in the 3800-4200 A window and normalizes
each spectrum to unit L2 norm. Requires Python 3 and NumPy.
"""

from pathlib import Path
import argparse
import csv
import hashlib
import json

import numpy as np


def main():
    data_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--raw-file", type=Path,
        default=data_dir / "raw" / "spec4000.npz",
    )
    args = parser.parse_args()
    raw_file = args.raw_file.resolve()
    source = json.loads((data_dir / "sources.json").read_text())
    raw_sha256 = hashlib.sha256(raw_file.read_bytes()).hexdigest()
    if raw_sha256 != source["sha256"]:
        raise ValueError("Raw input differs from the preserved source checksum.")

    with np.load(raw_file, allow_pickle=False) as data:
        spectra = data["spectra"]
        if spectra.shape != (4000, 1000):
            raise ValueError(f"Unexpected raw spectrum dimensions: {spectra.shape}")
        wavelength = 10 ** (data["coeff0"] + data["coeff1"] * np.arange(1000))
        columns = (wavelength >= 3800) & (wavelength <= 4200)
        galaxies = data["spec_cln"] == 2
        masked_in_window = data["mask"][:, columns].any(axis=1)
        keep = galaxies & ~masked_in_window
        # Extract observed flux in the 3800-4200 A window.
        X = spectra[keep][:, columns].astype(float)

    norms = np.linalg.norm(X, axis=1)
    if X.shape != (3767, 109) or not np.isfinite(X).all():
        raise ValueError("Unexpected filtered dimensions or nonfinite flux.")
    if not np.isfinite(norms).all() or (norms <= 0).any():
        raise ValueError("Cannot normalize a zero or nonfinite spectrum.")
    X /= norms[:, None]
    retained_rows = np.flatnonzero(keep) + 1
    np.savetxt(
        data_dir / "sdss_blue_input.csv.gz", X, delimiter=",",
        header=",".join(f"lambda_{w:.3f}" for w in wavelength[columns]), comments="",
    )
    np.savetxt(
        data_dir / "sdss_blue_retained_rows.txt", retained_rows, fmt="%d",
        header="1-based row numbers in original spec4000.npz",
    )
    # Save the wavelength grid, original row norms, and summary metadata.
    with (data_dir / "wavelength_grid.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["original_column_1based", "wavelength_angstrom"])
        writer.writerows(zip(np.flatnonzero(columns) + 1, wavelength[columns]))
    with (data_dir / "normalization.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["original_row", "original_window_L2_norm"])
        writer.writerows(zip(retained_rows, norms))
    audit = {
        "raw_file": str(raw_file), "raw_sha256": raw_sha256,
        "n_raw": int(spectra.shape[0]), "p_raw": int(spectra.shape[1]),
        "n_galaxy": int(galaxies.sum()),
        "n_galaxy_removed_masked_window": int((galaxies & masked_in_window).sum()),
        "n_retained": int(X.shape[0]), "p_window": int(X.shape[1]),
        "window_angstrom": [3800, 4200],
        "normalization": "per-spectrum unit L2 norm in the selected window",
        "pca_reconstruction": False, "imputation": False,
        "column_standardization": False,
        "processed_matrix_sha256": hashlib.sha256(X.tobytes()).hexdigest(),
    }
    (data_dir / "preprocessing.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
