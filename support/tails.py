"""Plot exact quotients and normalized tails at slack 15."""
from math import factorial,comb
from fractions import Fraction
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sys

def B(r,k):
    return sum(comb((r+k+2)//2-i,r-2*i)*comb(k+i,i) for i in range(r//2+1))
def run(out):
    navy='#142b40'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'mathtext.fontset':'dejavusans',
        'pdf.fonttype':42,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,
        'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9aabb3',
        'axes.linewidth':0.7,'axes.axisbelow':True,'legend.frameon':False,'legend.fontsize':8.4})
    fig,(ax,bx)=plt.subplots(1,2,figsize=(7.04,3.25))
    for k in (ax,bx): k.grid(axis='y',color='#d9e1e5',lw=.6);k.tick_params(length=3,width=.7,pad=4)
    ax.set_title('(a)  Changing peak positions',loc='left',pad=9,fontsize=10.3,fontweight='bold',color=navy)
    bx.set_title('(b)  Convergence to the tail law',loc='left',pad=9,fontsize=10.3,fontweight='bold',color=navy)
    bx.axhline(1,c=navy,lw=.9,ls=(0,(3,2)))
    r=15
    for j,col,mark in [(1,'#087d80','o'),(3,'#4266a4','s'),(4,'#ac5a20','D'),(5,'#94255c','^')]:
        c=j+(r-j)%2
        def ratio(h):
            k=c+2*int(h)
            return Fraction(B(r+3*j,k-j)*B(r-3*j,k+j),B(r,k)**2)
        L=Fraction(factorial(r)**2,factorial(r-3*j)*factorial(r+3*j))
        ht=list(range(0,73))
        vals=[ratio(h) for h in ht]
        peak=max(vals); mode=vals.index(peak)
        print('gap',j,'peak column',c+2*mode,'max',float(peak))
        ax.plot([c+2*h for h in ht],[float(v/peak) for v in vals],c=col,lw=1.4)
        ax.scatter([c+2*mode],[1],s=26,color=col,marker=mark,zorder=5,edgecolor='white',lw=.5)
        grid=sorted(set(int(round(i)) for i in np.geomspace(1,1e5,240)))
        y=[float((ratio(h)/L-1)*h/(33*j*j)) for h in grid]
        bx.plot(grid,y,color=col,lw=1.4,marker=mark,markersize=3.8,markevery=[12,52,105,167],label='$j='+str(j)+'$')
    ax.set(xlabel='Central column  $k$',ylabel='Fraction of peak height',xlim=(0,145),ylim=(-.025,1.065))
    bx.set_xscale('log')
    bx.set(xlabel='Step index  $h$',ylabel='Normalized tail  $Y_h$',xlim=(1,1e5),ylim=(-.05,3.45))
    bx.set_xticks(10.**np.arange(6))
    fig.legend(*bx.get_legend_handles_labels(),ncols=4,loc='lower center',bbox_to_anchor=(.52,-.01))
    fig.subplots_adjust(left=.085,bottom=.275,right=.98,top=.857,wspace=.34)
    fig.savefig(Path(out)/'tails.pdf',metadata={'CreationDate':None,'Creator':None,'Producer':None})
    plt.close(fig)
if __name__=='__main__':run(sys.argv[1])
