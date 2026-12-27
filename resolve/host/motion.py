"""Exploratory spatial weighting that moves with the pointing, fit outside held-out blocks."""
from shape import (read, design_grid, save, residual, transform, Test, FB, D)
import numpy as np
import pandas as pd


def varying(W,bwing,r,coord,ix,X,quiet,fold):
    derivative=(bwing.sum(axis=1)[:,None]*W-bwing)/r[:,None]
    applied=np.empty_like(W)
    value=np.empty(len(W))
    for k in np.unique(fold):
        use=fold==k
        train=quiet & ((ix<ix[use].min()-49)|(ix>ix[use].max()+49))
        mu=W[train].mean(axis=0)
        z=(coord-coord[train].mean(axis=0))/coord[train].std(axis=0)
        aug=np.column_stack([np.ones(len(z)),z])
        data=((W[train]-mu)[:,None,:]*aug[train,:,None]).reshape(train.sum(),-1)
        direction=(derivative[train].T@aug[train]/train.sum()).T.ravel()
        res=residual(X[train],data)
        S=(res.T@res)/train.sum()
        v=np.diag(S)
        weight=np.linalg.solve(S+np.diag(.01*np.maximum(v,.01*np.median(v))),direction)
        weight/=direction@weight
        applied[use]=aug[use]@weight.reshape(4,-1)
        value[use]=((W[use]-mu)*applied[use]).sum(axis=1)
    return applied,value


class Moving(Test):
    def __init__(self,img,col,mode,reference,X,quiet,half,grid,coord,ix,fold):
        self.M=transform(col,mode)
        wing=img@self.M
        self.r=wing.sum(axis=1)/img.sum(axis=1)
        self.W=wing/wing.sum(axis=1,keepdims=True)
        self.X=X
        self.half=half
        self.applied,centered=varying(self.W,reference@self.M,self.r,coord,ix,X,quiet,fold)
        # Keep the uncentered dot product to evaluate injected losses exactly.
        self.value=(self.W*self.applied).sum(axis=1)
        self.centered=centered
        self.box,self.G,self.energy,self.steps=grid
        self.score=(centered@self.G)/self.energy
        self.parts=np.array([(centered[m]@self.G[m,0])/(self.G[m,0]@self.box[m,0])
                             for m in [~half,half]])
        self.i,self.j=np.nonzero(self.box)
        self.amt=self.box[self.i,self.j]*D


def main():
    h,ix,X,quiet,half,pix,cnt,col,companion,records,pixels=read()
    fold=ix*8//len(h)
    coord=records[['x','y','index']].to_numpy()
    grid=design_grid(h,ix,X,quiet,fold)
    ref=companion()
    checks=[]
    total=pix.sum(axis=1)
    F=-total/np.median(total[quiet])
    direct=(F@grid[1])/grid[2]
    control=direct[1:]
    high=control>=np.quantile(control,.9)
    for mode in ['sum551','pixels','sum_both','omit551']:
        test=Moving(pix,col,mode,ref,X,quiet,half,grid,coord,ix,fold)
        result=test.compare(ref)
        s=test.score[1:]
        checks.append(dict(mode=mode,**result,corr=np.corrcoef(s,control)[0,1],
                           mean_top=s[high].mean(),mean_all=s.mean(),direct=direct[0]))
        if mode=='sum551':
            primary=test
    print(pd.DataFrame(checks).round(4).to_string(index=False),flush=True)
    save(pd.DataFrame(checks),'motion')
    A,B,_=primary.simulate(ref)
    save(pd.DataFrame(dict(shift=primary.steps,energy=primary.energy,observed=primary.score,
                            added_A=A,added_B=B,direct=direct)),'moved_replays')
    frame=records[['index']].copy()
    frame['fold']=fold
    frame['centered']=primary.centered
    frame['shape']=primary.value
    frame['template_residual']=primary.G[:,0]
    frame['wing_fraction']=primary.r
    frame['B_fraction']=(ref@primary.M).sum(axis=1)
    frame['B_projection']=((ref@primary.M)*primary.applied).sum(axis=1)
    frame['total']=F
    save(frame,'moved')
    save(primary.drops(records,fold),'omissions')
    stress=[]
    for k in ['linear','1','4','5']:
        for x,y in ([(0,0)]+[(s,0) for s in [-.3,-.15,.15,.3]]+[(0,s) for s in [-.3,-.15,.15,.3]]):
            b=companion(k,x,y)
            for f in ([FB,.035,.08] if x==0 and y==0 else [FB]):
                primary_scene=(pix/total[:,None]-f*b)/(1-f)
                neg=-np.minimum(primary_scene,0).sum(axis=1)
                stress.append(dict(prf=k,x=x,y=y,fraction=f,negative=np.mean(neg>0),
                                   mass50=np.median(neg),mass99=np.quantile(neg,.99),
                                   **primary.compare(b,f)))
    save(pd.DataFrame(stress),'moved_response')
    print(pd.DataFrame(stress).groupby('prf')[['power','expect_B','mismatch','supports']].agg(['min','max']))

if __name__=='__main__':
    main()
