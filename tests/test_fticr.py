"""
Unit tests for MALDI-FTICR fine isotopic preservation and multi-scan co-addition.
"""

import os
import numpy as np
import pytest

from zoomzmrt.fticr_reader import _fticr_centroid, _fticr_coadd


def test_fticr_fine_isotopic_preservation():
    """Verify FTICR centroiding preserves fine isotopic splits separated by < 10 mDa."""
    mz_arr = np.array([1200.500, 1200.501, 1200.502, 1200.508, 1200.509, 1200.510])
    int_arr = np.array([5000.0, 10000.0, 5000.0, 4000.0, 8000.0, 4000.0])

    c_mz, c_int = _fticr_centroid(mz_arr, int_arr, resolving_power=500000.0, sn_threshold=2.0)
    assert len(c_mz) == 2
    assert abs(c_mz[0] - 1200.501) < 0.0005
    assert abs(c_mz[1] - 1200.509) < 0.0005


def test_fticr_multi_scan_coadd():
    """Verify FTICR multi-scan co-addition preserves intensities and centroid positions."""
    scan1_mz = np.array([1500.100, 1500.200])
    scan1_int = np.array([1000.0, 2000.0])

    scan2_mz = np.array([1500.101, 1500.201])
    scan2_int = np.array([1000.0, 2000.0])

    all_mz = np.concatenate([scan1_mz, scan2_mz])
    all_int = np.concatenate([scan1_int, scan2_int])
    sort_idx = np.argsort(all_mz)

    # Aggregation = mean (scale_factor = 0.5)
    mean_mz, mean_int = _fticr_coadd(
        all_mz[sort_idx],
        all_int[sort_idx],
        cluster_gap_da=0.005,
        scale_factor=0.5,
    )
    assert len(mean_mz) == 2
    assert abs(mean_mz[0] - 1500.1005) < 0.0001
    assert abs(mean_int[0] - 1000.0) < 0.1
    assert abs(mean_int[1] - 2000.0) < 0.1

    # Aggregation = sum (scale_factor = 1.0)
    sum_mz, sum_int = _fticr_coadd(
        all_mz[sort_idx],
        all_int[sort_idx],
        cluster_gap_da=0.005,
        scale_factor=1.0,
    )
    assert len(sum_mz) == 2
    assert abs(sum_int[0] - 2000.0) < 0.1
    assert abs(sum_int[1] - 4000.0) < 0.1


def test_fticr_adaptive_coadd_gap():
    """Verify that adaptive cluster gap scales with resolving power."""
    mz_arr = np.array([1500.1000, 1500.1008, 1500.2000])
    int_arr = np.array([1000.0, 1000.0, 2000.0])

    # At R = 500,000, adaptive gap ~ (1500 / 500000) * 0.4 = 0.0012 Da
    # Points 1500.1000 and 1500.1008 (diff 0.0008 Da < 0.0012) are co-added
    coadd_mz, coadd_int = _fticr_coadd(mz_arr, int_arr, resolving_power=500000.0, scale_factor=1.0)
    assert len(coadd_mz) == 2
    assert abs(coadd_mz[0] - 1500.1004) < 0.0001
    assert abs(coadd_int[0] - 2000.0) < 0.1


def test_bruker_d_reader_on_real_data():
    """Verify parsing a native Bruker .d folder with parse_bruker_fticr_d."""
    from pathlib import Path
    from zoomzmrt.fticr_reader import parse_bruker_fticr_d

    test_d = Path(os.path.join((os.environ.get("PARQUET_MASTER") or os.path.join(os.path.expanduser("~"), "Documents", "parquet_master")), r"_staging\zenodo_13151059\Plate 27 Acid TFA MALDI FTICR\Piage Plate 27 Acid TFA MALDI FTICR\06102022-Pauline\1.d"))
    if not test_d.exists():
        pytest.skip("Test Bruker .d directory not found")

    rec, qc = parse_bruker_fticr_d(
        file_path=test_d,
        dataset_id="test_fticr_dataset",
        centroid=True,
    )
    assert rec["dataset_id"] == "test_fticr_dataset"
    assert rec["sample_id"] == "1"
    assert rec["n_peaks"] > 100
    assert len(rec["mz"]) == rec["n_peaks"]
    assert len(rec["intensity"]) == rec["n_peaks"]
    assert qc.base_peak_mz > 500.0
    assert qc.measured_resolving_power is not None
    assert qc.measured_resolving_power > 50000.0


