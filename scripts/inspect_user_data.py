"""Describe every .dta in the user's data folder (variables, types, labels, N)."""
from pathlib import Path
import pandas as pd

P = Path(r"D:\DeskBox\文件夹\计量经济学\python实现\data")
for f in sorted(P.glob("*.dta")):
    try:
        df = pd.read_stata(f, convert_categoricals=False)
    except Exception as e:
        print(f"\n### {f.name}: ERROR {e}")
        continue
    cols = ", ".join(f"{c}({df[c].dtype})" for c in df.columns)
    print(f"\n### {f.name}  N={len(df)}")
    print(f"    {cols}")
