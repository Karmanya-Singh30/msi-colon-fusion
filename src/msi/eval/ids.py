"""One patient-id normaliser used by every split, guard and baseline."""
import unicodedata

import pandas as pd


def normalise_patient_id(x) -> str:
    """NFKC, drop spaces/control/zero-width/BOM, upper-case, '_' -> '-', first 12 chars (TCGA patient barcode)."""
    s = unicodedata.normalize("NFKC", str(x))
    s = "".join(c for c in s if unicodedata.category(c) not in ("Cf", "Zs", "Cc"))
    return s.upper().replace("_", "-")[:12]


def normalise_series(s: pd.Series) -> pd.Series:
    return s.map(normalise_patient_id)
