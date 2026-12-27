"""Small indexed source-ID queries for archive requests exceeding TAP timeouts."""
from concurrent.futures import ThreadPoolExecutor
from retrieve import TAP,ROOT,SCR,requests,pd,np


def one(args):
    what, j, group = args
    f = SCR/f'{what}_{j}.csv'
    if not f.exists():
        columns = (ROOT/(what+'.adql')).read_text().split('FROM')[0].replace('t.key_id, ','')
        if what == 'hosts':
            col = 'g.source_id'
            base = columns+' FROM gaiadr4.gaia_source AS g WHERE g.phot_g_mean_mag<18 AND '
        else:
            col = 'e.source_id'
            base = columns+(' FROM gaiadr4.vari_eclipsing_binary AS e '
                            ' JOIN gaiadr4.gaia_source AS g ON e.source_id=g.source_id WHERE ')
        terms = [f'{col} BETWEEN {r.first_id} AND {r.last_id}' for r in group.itertuples()]
        sql = base+'('+' OR '.join(terms)+')'
        data = dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', MAXREC=100000,
                    QUERY=sql, PHASE='RUN')
        res = requests.post(TAP, data=data, allow_redirects=False, timeout=90)
        if 'Location' not in res.headers:
            raise ValueError(res.status_code,res.text[-350:])
        url = res.headers['Location'].replace('http://','https://')
        print(j,url,flush=True)
        from retrieve import receive
        receive(url,f.stem)
    d = pd.read_csv(f)
    assert len(d) < 100000
    print(what,j,len(d),flush=True)
    keep = []
    for r in group.itertuples():
        keep.append(d[d.source_id.between(r.first_id,r.last_id)].assign(key_id=r.key_id))
    return pd.concat(keep)


def bounded(args):
    what,j,g=args
    try:
        # Splitting a large OR expression reduces the cost of the archive join.
        if (SCR/f'{what}_{j}a.csv').exists():
            raise TimeoutError
        return one(args)
    except (RuntimeError,TimeoutError,requests.RequestException):
        if len(g)<=35:
            raise
        m=len(g)//2
        return pd.concat([bounded((what,j+'a',g.iloc[:m])),
                          bounded((what,j+'b',g.iloc[m:]))])


def direct(name):
    t = pd.read_csv(ROOT/(name+'_ranges.csv'))
    work=[]
    for j,g in t.groupby(np.arange(len(t))//500):
        if len(g)>125 and not (SCR/f'{name}_{j:03}.csv').exists():
            work.extend([(name,f'{j:03}_{k}',b) for k,b in
                         g.groupby(np.arange(len(g))//125)])
        else:
            work.append((name,f'{j:03}',g))
    with ThreadPoolExecutor(2) as pool:
        a=pd.concat(pool.map(bounded,work))
    a=a.sort_values(['key_id','source_id'])
    assert not a.duplicated(['key_id','source_id']).any()
    a.to_csv(SCR/(name+'.csv'),index=False)
    a.to_csv(ROOT/(name+'_sky.csv.gz'),index=False,compression={'method':'gzip','mtime':0})


if __name__ == '__main__':
    import sys
    direct(sys.argv[1])
