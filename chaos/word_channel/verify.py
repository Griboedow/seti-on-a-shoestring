"""Audit every message, missing position, ideal distance and receiver score."""
import numpy as np
import pandas as pd
import channel as c
import parity


def equal(name,q):
    pd.testing.assert_frame_equal(q,pd.read_csv(c.HERE/(name+".csv")),check_dtype=False,
                                  check_exact=False,rtol=1.e-9,atol=1.e-10)


def independent(p,z,f):
    # Work in real Q and U. Diagonal cost is the measured zero-offset residual.
    a,b = z.real,z.imag
    alpha = np.pi*p/90
    h = 1.-f+f*np.cos(alpha)
    v = f*np.sin(alpha)
    tx = np.arctan2(h*b+v*a,h*a-v*b)*90/np.pi
    want = np.arctan2(v,h)*90/np.pi
    err = np.abs(tx[:,None]-want[None,:])
    err = np.minimum(err,180.-err)**2
    for j in range(5):
        allowed = [i for i in range(4) if i+1!=j]
        d = err[:,:,allowed].sum(axis=2)
        word = bits = 0.
        for n,row in enumerate(d):
            choices = np.flatnonzero(row<=row.min()+1.e-9)
            word += float(n in choices)/len(choices)
            bits += sum(1.-(int(n)^int(m)).bit_count()/4. for m in choices)/len(choices)
        yield word/16,bits/16


def check():
    c.pin()
    parity.pin()
    t = c.run()
    q,d = c.report(t)
    for k,v in zip(("ideal","blocks","summary","comparison"),(c.ideal(),t,q,d)):
        equal(k,v)
    revised = parity.run()
    for k,v in zip(("ideal","blocks","summary","comparison","precision"),revised):
        equal("parity_"+k,v)
    books = c.books()|parity.books()
    ideal = pd.concat([c.ideal(),revised[0]])
    for name,p in books.items():
        assert abs(p).max()<=12.
        np.testing.assert_allclose((p*p).mean(axis=0),72.)
        for missing in range(5):
            distinct = np.unique(np.round(p[:,np.arange(1,5)!=missing],9),axis=0)
            row = ideal[(ideal.code==name)&(ideal.missing==missing)].iloc[0]
            assert len(distinct)/16==row.word
    for name,u in parity.seeds().items():
        x = books[name]/12.
        np.testing.assert_allclose(x[:,1:],1.-2.*x[:,:-1]**2,atol=2.e-15)
        np.testing.assert_array_equal(x>0,c.BITS)
        if name=="parity":
            np.testing.assert_array_equal(np.sign(1.-2.*x[:,-1]**2),np.prod(2*c.BITS-1,axis=1))
            assert np.all(u*64%2==1)
        else:
            assert np.all(u*32%2==1)
            np.testing.assert_allclose(x[:8,1:],x[8:,1:],atol=1.e-14)
    allrows = pd.concat([t,revised[1]])
    assert len(allrows)==34*4*5*5
    local = allrows[allrows.model=="local"].set_index(["burst","block","code","missing"])
    for burst,k,z,f in c.blocks():
        for name,p in books.items():
            answer = np.array(list(independent(p,z,f)))
            v = local.loc[[(burst,k,name,i) for i in range(5)],["word","bit"]].to_numpy()
            np.testing.assert_allclose(v,answer,atol=1.e-12)
    print("Verified 16 messages, 5 encoders, 34 measured blocks and all single erasures.")


if __name__=="__main__":
    check()
