"""Defaults for new desktop methods and display settings."""


def default_method():
    return {
        # MS1 ions, charge states and mass tolerances
        'ion': '+H',
        'charges': [1, 2, 3],
        'max_charge': 3,
        'max_isotope': 8,
        'ppm': 10.0,
        'spacing_tolerance_mz': 0.0015,
        'spacing_tolerance_ppm': 15.0,
        'ms1_mass_error_ppm': 10.0,
        # Retention time and mass range
        'full_rt': True,
        'rt_min': 0.0,
        'rt_max': 60.0,
        'full_mz': True,
        'mz_min': 100.0,
        'mz_max': 3000.0,
        # Peak and score filters
        'abs_height_enabled': False,
        'min_height': 0.0,
        'rel_height_enabled': False,
        'relative_height_pct': 0.0,
        'score_operator': '>',
        'score_threshold': 0.0,
        'high_threshold': 80.0,
        # MS2 matching
        'ms2_mode': 'DDA',
        'dda_ms2_window_min': 1.0,
        'dia_ms2_window_sec': 10.0,
        'ms2_precursor_ppm': 20.0,
        'ms2_fragment_ppm': 20.0,
        'ms2_min_relative_intensity_pct': 0.1,
        # Acquisition, extraction and display traces
        'instrument_vendor': 'Auto',
        'extraction_mode_type': 'Glycan',
        'extract_ecc': True,
        'extract_ms2_evidence': True,
        'smooth_points': 7,
        # RNA and isotope checks
        'rna_charge_min': 1,
        'rna_charge_max': 1,
        'rna_polarity': 'positive',
        'rna_mminus1_ratio_max': 0.01,
        'rna_mminus1_background_sigma': 3.0,
        'rna_mminus1_consecutive_scans': 3,
        'near_mass_ratio_auto': True,
        'near_mass_ratio_min': 0.0,
        'near_mass_ratio_max': 100.0,
    }


def default_display_options():
    return {
        'decimals': 3,
        'fill': True,
        'fill_alpha': 95,
        'labels': True,
        'vertical_labels': True,
        'label_rt': True,
        'line_width': 1.6,
    }
