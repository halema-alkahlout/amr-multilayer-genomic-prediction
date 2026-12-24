#!/usr/bin/env python3

import joblib
import numpy as np
import pandas as pd


class FrozenFeatureVector:
    """
    Builds the exact predictor vector expected by the frozen
    XGBoost model.

    The feature-order pickle is authoritative.
    """

    def __init__(self, feature_order_file):
        self.feature_order_file = feature_order_file

        self.features = joblib.load(feature_order_file)

        if not isinstance(self.features, (list, tuple)):
            raise TypeError(
                "Frozen feature order must be a list or tuple."
            )

        self.features = list(self.features)

        if len(self.features) != 2767:
            raise ValueError(
                f"Expected 2767 frozen features, "
                f"found {len(self.features)}."
            )

        if len(set(self.features)) != len(self.features):
            raise ValueError(
                "Frozen feature order contains duplicate feature names."
            )

    def empty(self):
        """
        Return a zero-filled feature vector with the exact
        frozen feature order.
        """

        return pd.DataFrame(
            np.zeros((1, len(self.features)), dtype=np.float32),
            columns=self.features
        )

    def validate(self, df):
        """
        Validate an already constructed feature DataFrame.
        """

        if not isinstance(df, pd.DataFrame):
            raise TypeError("Feature matrix must be a pandas DataFrame.")

        if len(df) != 1:
            raise ValueError(
                f"Expected exactly one isolate, found {len(df)} rows."
            )

        missing = [
            f for f in self.features
            if f not in df.columns
        ]

        extra = [
            c for c in df.columns
            if c not in self.features
        ]

        if missing:
            raise ValueError(
                f"Missing {len(missing)} frozen features. "
                f"First missing features: {missing[:10]}"
            )

        if extra:
            print(
                f"WARNING: {len(extra)} extra columns will be ignored."
            )

        result = df[self.features].copy()

        for col in result.columns:
            result[col] = pd.to_numeric(
                result[col],
                errors="coerce"
            )

        if result.isna().any().any():
            nan_count = int(result.isna().sum().sum())

            raise ValueError(
                f"Feature vector contains {nan_count} NaN values."
            )

        if not np.isfinite(result.to_numpy()).all():
            raise ValueError(
                "Feature vector contains non-finite values."
            )

        return result

    def set_features(self, df, values):
        """
        Set named feature values into a feature DataFrame.

        Unknown feature names are rejected so that a typo cannot
        silently create a feature that the model never sees.
        """

        unknown = [
            f for f in values
            if f not in self.features
        ]

        if unknown:
            raise KeyError(
                "Attempted to set unknown frozen features: "
                + ", ".join(unknown[:20])
            )

        for feature, value in values.items():
            df.at[0, feature] = value

        return df

    def summary(self):
        """
        Return frozen feature-layer boundaries.
        """

        boundaries = [
            ("AMRFinder", 0, 300),
            ("PlasmidFinder", 300, 364),
            ("SnpEff_Gene", 364, 388),
            ("SnpEff_summary", 388, 389),
            ("MOB-suite", 389, 2548),
            ("ProteinV2", 2548, 2749),
            ("IntegronFinder", 2749, 2767),
        ]

        return boundaries


if __name__ == "__main__":

    feature_file = (
        "/mnt/c/Users/HP/Desktop/AMPICILIN/"
        "FINAL_PIPELINE/model/"
        "final_model_feature_order.pkl"
    )

    builder = FrozenFeatureVector(feature_file)

    print("=" * 70)
    print("FROZEN FEATURE VECTOR CHECK")
    print("=" * 70)

    print("Feature count:", len(builder.features))

    print("\nLayer boundaries:")

    for name, start, end in builder.summary():
        print(
            f"{name:20s} "
            f"{start:4d}:{end:<4d} "
            f"count={end-start}"
        )

    vector = builder.empty()

    print("\nEmpty vector shape:", vector.shape)

    validated = builder.validate(vector)

    print("Validation: PASSED")
    print("Validated shape:", validated.shape)

    print("\nFirst feature:")
    print(validated.columns[0])

    print("\nLast feature:")
    print(validated.columns[-1])

    print("\nTotal non-zero values:")
    print(int((validated != 0).sum().sum()))

    print("\nFROZEN FEATURE VECTOR ENGINE: OK")
