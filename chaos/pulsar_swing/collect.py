"""Acquire the specified windows by byte position alone, leaving polarization unopened."""
import json
import numpy as np
from archive import HERE, Reader, TABLE, META, STRIP, FILES, PERIOD, GROUPS, SHIFT, pin
from pilot import PLAN, PILOT

SPEC = ["pilot_lock.json","collect.py"]


def spans():
    phase = json.loads((HERE/"pilot.json").read_bytes())["timing"]["phase"]
    offset = int(SHIFT.min())
    count = 1024+int(np.ptp(SHIFT))
    for label,rotations in GROUPS.items():
        for n in rotations:
            center = phase+round(n*PERIOD)
            yield label,n,center,center-800+offset,count


def collect(online=False):
    pin("intake.json",PLAN)
    pin("pilot_lock.json",PILOT)
    pin("windows.json",SPEC,online)
    src = Reader("obs",online)
    for label,n,center,start,count in spans():
        assert 18000<start<start+count<FILES["obs"][2]*FILES["obs"][3]
        while count:
            row,j = divmod(start,src.block)
            src.metadata(row)
            a = TABLE+row*(src.block*STRIP+META)+META+j*STRIP
            k = min(count,src.block-j)
            src.fetch(a,k*STRIP)
            start,count = start+k,count-k
        print(label,n,center,flush=True)
    src.close("observation")


if __name__=="__main__":
    collect(online=True)
