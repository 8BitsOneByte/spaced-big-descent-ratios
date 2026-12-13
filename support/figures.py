"""Numerical illustrations. All decisions on peak positions come from bracket.py."""
from location import seeds
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter,MultipleLocator
from pathlib import Path
import sys

def run(inp,out):
    out=Path(out)
    P=np.load(inp,allow_pickle=False)
    assert P.shape[0]>2702
    with (out/'examples.tex').open('x',encoding='ascii') as f:
        print(r'\begin{tabular}{rrrrrrr}',r'\toprule',
            r'$a$ & $j=1$ & $j=2$ & $j=3$ & $j=5$ & $j=10$ & $j=a$\\',r'\midrule',sep='\n',file=f)
        for a in (1,2,3,5,10,20,50,100):
            print(' & '.join([str(a)]+[str(int(P[3*a+2,j])) if j<=a else '---' for j in (1,2,3,5,10,a)])+r'\\',file=f)
        print(r'\bottomrule',r'\end{tabular}',sep='\n',file=f)
    vals=seeds()
    u=np.linspace(0,1,len(vals))
    C=(1+3*vals[:,0])/2
    G=(5+3*vals[:,1])/2
    q0=-np.gradient(C,u)
    assert min(np.diff(q0))>0
    print('Numerical change fraction',np.trapezoid(np.minimum(1,q0),u))
    under=[(a,np.count_nonzero(np.diff(P[3*a+2,1:a+1]))/(a-1)) for a in (80,200,300,500,900)]
    print('Observations',under)
    assert all(np.all(np.diff(P[r,1:r//3+1])<=0) for r in range(3,len(P)))
    for a in (80,900):
        r=3*a+2
        j=np.arange(1,a+1)
        t=3*j/r
        err=P[r,j]-r*np.interp(t,u,C)-np.interp(t,u,G)
        print(a,'min max error',err.min(),err.max())
    navy='#142b40'; teal='#087d80'; orange='#b65725'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'mathtext.fontset':'dejavusans',
        'pdf.fonttype':42,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,
        'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9aabb3',
        'axes.linewidth':0.7,'axes.axisbelow':True,'legend.frameon':False,'legend.fontsize':8})
    fig,(ax,bx)=plt.subplots(1,2,figsize=(7.04,2.98))
    for k in (ax,bx): k.grid(axis='y',color='#d9e1e5',lw=.6);k.tick_params(length=3,width=.7,pad=4)
    ax.set_title('(a)  Length profile',loc='left',pad=9,fontsize=10.5,fontweight='bold',color=navy)
    ax.plot(u,3*C,color=teal,lw=1.7,label='Limit')
    ax.scatter(np.arange(1,81)/80,P[242,1:81]/80,s=6,color=orange,linewidth=0,label='Distance 80')
    ax.set(xlabel='Relative gap  $j/a$',ylabel='Optimal length  $N_a(j)/a$',xlim=(-.025,1.025),ylim=(9.35,14.18))
    ax.xaxis.set_major_locator(MultipleLocator(.25))
    ax.legend(loc='lower left')
    bx.set_title('(b)  Rounding error',loc='left',pad=9,fontsize=10.5,fontweight='bold',color=navy)
    x=np.sort(err)
    bx.plot([-1.5,1.5],[0,1],color=teal,lw=1.7,label='Uniform limit')
    bx.step(x,np.arange(1,len(x)+1)/len(x),where='post',color=orange,lw=1.0,label='Distance 900')
    bx.set(xlabel='Signed error in length',ylabel='Cumulative proportion',xlim=(-1.56,1.56),ylim=(-.015,1.025))
    bx.set_xticks([-1.5,-.75,0,.75,1.5],['−1.5','−0.75','0','0.75','1.5'])
    bx.legend(loc='upper left')
    fig.subplots_adjust(left=.085,bottom=.205,right=.98,top=.857,wspace=.34)
    fig.savefig(out/'lengths.pdf',metadata={'CreationDate':None,'Creator':None,'Producer':None})
    plt.close(fig)
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
