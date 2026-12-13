"""Integer checks on the runs and an illustration of their limiting distributions."""
from pathlib import Path
import numpy as np
import sys,math
from location import entries,location,m
def kappa():
    m.mp.dps=55
    x=location(0)[0]
    g=lambda w:entries(w)[1]
    return float(-m.diff(g,x,3)/(24*m.diff(g,x,2)))

def run(inp,out=None):
    if not __debug__:raise RuntimeError
    P=np.load(inp,allow_pickle=False)
    k=kappa()
    print('Approximate curvature coefficient',k,'logarithmic coefficient',1/(4*k))
    first=[];longest=[];count=0
    for a in range(1,(len(P)-3)//3+1):
        seq=P[3*a+2,1:a+1].astype(np.int64)
        assert np.all(seq%3==2) and np.all(np.diff(seq)<=0)
        z=(seq-2)//3
        ms=np.diff(np.r_[0,np.flatnonzero(np.diff(seq))+1,a])
        first.append(ms[0]*math.sqrt(k/a))
        longest.append(ms.max()*math.sqrt(k/a))
        # A pair of cumulative sums evaluates all multiplicity tails.
        n=np.bincount(ms,minlength=a+1)
        gt=np.cumsum(n[:0:-1])[::-1]
        target=np.r_[np.cumsum(gt[::-1])[::-1],0]
        assert target[0]==a and a+2*sum(target[1:])==sum(ms**2)
        prefix=np.r_[0,np.cumsum(z)]
        idx=np.arange(a+1)
        for h in range(1,a+1):
            v=idx[:-h]+prefix[h:]-prefix[:-h]-prefix[h]
            assert max(v.max(),0)==target[h],(a,h)
            count+=1
        if a in (80,900,999):
            print('Distance',a,'distinct',len(ms),'top widths',ms[:7].tolist(),
                  'max width',ms.max(),'pairs',sum(ms**2))
    print('Integer count identities',count,'through distance',a,flush=True)
    if out is None:return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator
    navy='#142b40'; teal='#087d80'; orange='#b65725'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'mathtext.fontset':'dejavusans',
        'pdf.fonttype':42,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,
        'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9aabb3',
        'axes.linewidth':0.7,'axes.axisbelow':True,'legend.frameon':False,'legend.fontsize':8})
    fig,(ax,bx)=plt.subplots(1,2,figsize=(7.04,2.93))
    for f in (ax,bx):
        f.grid(axis='y',color='#d9e1e5',lw=.6);f.tick_params(length=3,width=.7,pad=4)
        f.xaxis.set_major_locator(MultipleLocator(.25))
        f.set(xlim=(-.025,1.035),ylim=(-.025,1.04),ylabel='Cumulative proportion')
    ax.set_title('(a)  Initial run',loc='left',pad=9,fontsize=10.5,fontweight='bold',color=navy)
    bx.set_title('(b)  Longest run',loc='left',pad=9,fontsize=10.5,fontweight='bold',color=navy)
    x=np.linspace(0,1,1001)
    y=np.linspace(1/math.sqrt(3),1,801)
    ax.plot(x,x*x,color=teal,lw=1.8,label='Limit')
    bx.plot(np.r_[0,y],np.r_[0,y*y-((1-y*y)/(2*y))**2],color=teal,lw=1.8,label='Limit')
    for f,data,label in [(ax,first,r'$J_a\sqrt{\kappa/a}$'),(bx,longest,r'$M_*\sqrt{\kappa/a}$')]:
        f.step(np.sort(data),np.arange(1,len(data)+1)/len(data),where='post',
               color=orange,lw=1.1,label='Distances 1 to '+str(len(data)))
        f.set_xlabel('Rescaled width  '+label)
        f.legend(loc='upper left')
    fig.subplots_adjust(left=.085,bottom=.22,right=.98,top=.857,wspace=.34)
    p=Path(out)/'runs.pdf'
    if p.exists():raise FileExistsError(p)
    fig.savefig(p,metadata={'CreationDate':None,'Creator':None,'Producer':None})
    plt.close(fig)
if __name__=='__main__':run(*sys.argv[1:])
