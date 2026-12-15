"""Reproduce the exploratory experiment 2 scan that informed the second plan."""
import numpy as np
import pandas as pd

from alignment import align
import archive as ar
import features as ft


def scan():
    rows = []
    for i in ar.COARSE:
        row = dict(setting=i)
        for label, member in [("up", i), ("down", 203-i)]:
            x = ar.array(70, 2, member).reshape(-1, ft.N, 6)
            y = x - x.mean(axis=1, keepdims=True)
            for name, group in [("all", y), ("first", y[:, :, :3]), ("last", y[:, :, 3:])]:
                row[f"{name}_{label}"] = np.median(align(group))
        rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    ft.save("alignment_scan", scan())
