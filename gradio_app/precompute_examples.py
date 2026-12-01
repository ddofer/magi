#!/usr/bin/env python3
"""Save model outputs for the app's built-in examples to data/example_results.pkl.gz.

The app then serves the examples (single-variant clicks and the prefilled batch)
without running the model. Rerun after changing the model, window or examples.
Run on CPU with the app's own settings so the saved results match the Space:

    python precompute_examples.py
"""

import gzip
import pickle

import pandas as pd

import app
from inference import CONTEXT_LEN, MODEL_NAME
from tracks import slim_profiles

variants = {}
for species, chrom, pos, ref, alt in app.EXAMPLE_VARIANTS:
    raw, profiles = app._run_model(species, chrom, pos, ref, alt)
    ranked = app._rank_tracks(app._prepare_results(raw, species).iloc[0], species)
    # Plain Python values, so the file does not depend on the pandas version.
    row = {k: (v.item() if hasattr(v, "item") else v) for k, v in raw.iloc[0].items()}
    variants[app._variant_cache_key(species, chrom, pos, ref, alt)] = {
        "row": row,
        "profiles": slim_profiles(profiles, ranked, max_tracks=app.PLOT_TRACK_LIMIT),
    }
    print(f"saved {species} {chrom}:{pos} {ref}>{alt}")

with gzip.open(app.EXAMPLE_RESULTS_FILE, "wb") as f:
    pickle.dump({"context_len": CONTEXT_LEN, "model": MODEL_NAME, "variants": variants}, f)
print(f"wrote {app.EXAMPLE_RESULTS_FILE} ({app.EXAMPLE_RESULTS_FILE.stat().st_size / 1e6:.1f} MB)")
