"""Apply the earlier frozen five-encoder comparison to new backgrounds."""
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"word_channel"))
import channel as words
import parity


def blocks(z,tab):
    for j,key in enumerate(("A","B"),1):
        m = tab.group==key
        v = z[m.to_numpy(),0].sum(axis=1)
        f = tab.loc[m,"f"].to_numpy()
        assert len(f)==len(v)
        for k in range(len(f)//4):
            cut = slice(4*k,4*k+4)
            yield "V"+str(j),k,v[cut],f[cut]


def records(z,tab):
    parity.pin()
    book = words.books()|parity.books()
    with patch.object(words,"blocks",lambda:blocks(z,tab)),patch.object(words,"books",lambda:book):
        t = words.run()
    q,_ = words.report(t)
    out = []
    for key in ("map","oscillator","cyclic","binary"):
        p = pd.concat([t[t.code=="parity"].assign(code="map"),t[t.code==key].assign(code="oscillator")])
        _,diff = words.report(p)
        out.append(diff.assign(reference=key))
    d = pd.concat(out,ignore_index=True)
    t,q,d = (x.replace({"burst":{"V1":"A","V2":"B"}}) for x in (t,q,d))
    return t,q,d
