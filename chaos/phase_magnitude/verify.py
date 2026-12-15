"""Verify branch probabilities, trigger identities and all paired analog-phase trials."""
import numpy as np
import pandas as pd
from dynamics import GENERATORS, check_partition, initial_control, trajectory, predict, signals
from experiment import HERE, SRC, PLAN, INPUT, pin, sample, run, summarize


def compare(name,df):
    pd.testing.assert_frame_equal(df,pd.read_csv(HERE/(name+".csv")),
                                  check_exact=False,check_dtype=False,rtol=2.e-8,atol=1.e-12)


def check():
    pin("plan.json",PLAN)
    pin("sources.json",INPUT)
    for n in (2,4,8,12,16):
        check_partition(n)
    compare("tolerance",pd.DataFrame([initial_control(n) for n in (4,8,12,16,20,24,32)]))
    x = trajectory(np.linspace(.00013,.99537,501),20)
    np.testing.assert_array_equal(predict(np.pi*x[:,:-1]/2,1),x[:,1:]>0)
    for z in signals(58298,1000,256).values():
        assert np.all(abs(z)<=np.pi/2)
    a,b = run()
    c = summarize(b)
    compare("sky",a)
    compare("trials",b)
    compare("summary",c)
    assert len(a)==8 and len(b)==2*32*len(GENERATORS)*2*4
    assert (c.n==32).all()
    # Check angular bounds directly on the unmodified projections without iterating x.
    for day,frame,idx,z in sample():
        for h in (1,2):
            valid = frame[:-h]==frame[h:]
            for direction in (0,1):
                r, = a[(a.mjd==day)&(a.direction==direction)&(a.horizon==h)].to_dict("records")
                angle = abs(np.angle(z[:-h,0,direction][valid]))
                if h==1:
                    expected = angle<np.pi/(2*np.sqrt(2))
                else:
                    # |1 - 2x²| < 1/sqrt(2).
                    bound = np.pi/2*np.sqrt((1+np.array([-1.,1.])/np.sqrt(2))/2)
                    expected = (angle>bound[0]) & (angle<bound[1])
                target = z[h:,0,1-direction].imag[valid]>0
                assert len(target)==r["n"] and (expected==target).sum()==r["hits"]
    ideal = b[b.case=="ideal"]
    assert (ideal[ideal.generator=="map"].acc==1.).all()
    assert (ideal[(ideal.generator=="one_step")&(ideal.horizon==1)].acc==1.).all()
    assert not ideal[(ideal.generator=="one_step")&(ideal.horizon==2)].groupby("seed").passed.all().any()
    assert not ideal[ideal.generator=="binary"].passed.any()
    print("All 65,536 sixteen-bit words, exact control tolerances and phase forecasts verified.")


if __name__=="__main__":
    check()
