"""Numerical reconstructions of the manuscript panels. Run from the kit root."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from analysis import *
plt.rcParams.update({'font.size':10,'axes.spines.right':False,'axes.spines.top':False,
                     'axes.titleweight':'bold','axes.titlelocation':'left','axes.titlepad':13,
                     'axes.labelcolor':'#223953','text.color':'#183449','axes.edgecolor':'#93a4af',
                     'pdf.fonttype':42,'figure.constrained_layout.w_pad':0.24})
ink,teal,copper,steel='#183b61','#007c76','#bd5627','#7696b5'
colors=[ink,teal,copper,steel,'#7e539b']
book=PdfPages(out/'figures.pdf')
def page(title,caption):
    global fig
    fig,ax=plt.subplots(1,2,figsize=(12,5.75))
    fig.subplots_adjust(top=.77,bottom=.21,left=.14,right=.97,wspace=.39)
    fig.text(.045,.90,title,weight='bold',size=17)
    fig.text(.045,.055,caption,size=10,color='#435f72')
    for a in ax:a.grid(axis='x',color='#e2eaef');a.set_axisbelow(True)
    return ax
def done(name):
    book.savefig(fig)
    fig.savefig(out/(name+'.png'),dpi=170)
    plt.close(fig)
def dots(a,groups,labels):
    y=np.arange(len(groups))[::-1]
    for j,label,mark,col in [(0,'Top1','o',ink),(1,'Joint','s',teal)]:
        X=[pct([x[j] for x in g]) if g[0][j]!=None else np.nan for g in groups]
        a.scatter(X,y,marker=mark,s=52,color=col,label=label)
    a.set_yticks(y,labels);a.set_xlabel('Success (%)');a.legend(loc='upper left',frameon=False,ncol=2);a.set_ylim(-.5,len(y)+.85)
def timeline(a,j):
    for arm,col,name in [('apex',ink,'Apex'),('gnina',copper,'GNINA 32/132')]:
        v=sorted(float(x['capped_s']) for x in cpu if x['arm']==arm and yes(x[j]))
        a.step([0,*v,240],np.r_[0,np.arange(1,len(v)+1),len(v)]*100/1396,where='post',label=name,c=col,lw=2)
    a.set(xlim=(0,240),ylim=(0,75),xlabel='Wall time (s)',ylabel='Successful complexes (%)')
    a.legend(frameon=False,loc='lower right')
pocket=['Apex+','Apex','GNINA 32/132','Matcha','RL++']
first=[values(m) for m in pocket+['KITE2 native','KITE2 CNN']]
a,b=page('1    |    First-pose recovery in a known pocket','1,396 complexes. Matcha and KITE2 controls use one run. Native KITE2 lacks complete PB22. Intervals resample receptor clusters.')
dots(a,first,pocket+['KITE2 native','KITE2 CNN'])
a.set_title('Three seeds for Apex+, Apex, GNINA and RL++')
eff=[r for r in src('Matched-effects') if r['metric']=='Top1' and (r['attempts']=='4188' or r['contrast']=='Apex+ vs Matcha')]
b.axvline(0,color=steel,ls='--')
for i,r in enumerate(eff):
    b.plot([float(r['low_pp']),float(r['high_pp'])],[i,i],c=teal,lw=2)
    b.plot(float(r['delta_pp']),i,'D',color=ink)
b.set_yticks(range(len(eff)),[r['contrast'] for r in eff],size=8)
b.set_title('Matched Top1 differences');b.set_xlabel('Percentage points (95% interval)')
done('Fig1')
labels=[' + '.join(s for i,s in enumerate(['K3','Q','G','GA']) if k&(8>>i)) for k in range(1,16)]
a,b=page('2    |    Candidate generation and pose selection','4,188 attempts per row. K3 = KITE3, Q = QVina2.1, G = embedded GNINA, GA = KITE-GA. Joint success requires Top1 and all 22 checks.')
y=np.arange(15)
for key,c,name in [('pool_hit',steel,'Pool'),('top1_hit',ink,'Top1'),('top1_joint',teal,'Joint')]:
    a.scatter([pct([yes(r[key]) for r in v]) for v in masks.values()],y,color=c,label=name)
a.set_yticks(y,labels,size=8);a.set_xlabel('Success (%)');a.set_title('Outcomes across all seeds')
a.legend(loc='lower left',bbox_to_anchor=(0,.93),frameon=False,ncol=3,fontsize=8);a.set_ylim(-.6,16.4)
for i in y:
    v=masks[i+1]
    points=[pct([yes(r['top1_pb22']) for r in v if r['seed']==str(s)]) for s in range(20261201,20261204)]
    b.plot([min(points),max(points)],[i,i],color=steel,lw=2)
    b.scatter(np.mean(points),i,color=copper,s=25)
b.set_yticks(y,labels,size=8);b.set_xlabel('Pass rate across all first poses (%)');b.set_title('PoseBusters pass rate, mean and range')
done('Fig2')
a,b=page('3    |    Paired four-core CPU runs','TRUBA, 1,396 pairs. Each run had 240 seconds. The 57 GNINA timeouts remain in the denominator.')
timeline(a,'top1_pb22');a.set_title('Joint success by deadline')
for j,(arm,name,col) in enumerate([('apex','Apex',ink),('gnina','GNINA 32/132',copper)]):
    v=[r for r in cpu if r['arm']==arm]
    b.barh(np.arange(3)+(.17 if j else -.17),[pct([yes(r[k]) for r in v]) for k in ['pool','top1','top1_pb22']],height=.3,color=col,label=name)
b.set_yticks(range(3),['Pool','Top1','Joint']);b.set(xlabel='Success (%)',xlim=(0,100),ylim=(-.5,3))
b.set_title('Paired endpoints');b.legend(frameon=False,ncol=2,fontsize=9)
done('Fig3')
a,b=page('S1    |    Repeatability of joint success','Each complex contributes three attempts. The right panel counts joint successes for each generator set.')
for i,v in sorted(masks.items()):
    cnt=Counter(r['case'] for r in v if yes(r['top1_joint']))
    dist=[1396-len(cnt)]+[sum(n==j for n in cnt.values()) for j in (1,2,3)]
    if i==15:
        a.bar(range(4),dist,color=[steel,copper,teal,ink])
        for j,n in enumerate(dist):a.text(j,n+8,str(n),ha='center')
    start=0
    for j,col in enumerate([steel,copper,teal,ink]):
        b.barh(i-1,dist[j],left=start,color=col,label=str(j) if i==1 else None); start+=dist[j]
a.set(xticks=range(4),ylabel='Complexes',xlabel='Successful seeds per complex');a.set_title('Standard Apex')
b.set_yticks(y,labels,size=8);b.legend(ncol=4,frameon=False,fontsize=8);b.set_ylim(-.7,16.6);b.set_title('Number of successful seeds')
done('FigS1')
no_box=['Blind Apex','DiffDock-L','Boltz-2']
def banded(m,i):
    return select(m,i,20261202 if m in no_box[:2] else None)
def heat(a,ms,title):
    z=np.array([[pct([x[1] for x in banded(m,i)]) for i in range(6)] for m in ms])
    a.grid(False);a.imshow(z,cmap='Blues',aspect='auto',vmin=0,vmax=90)
    a.set_yticks(range(len(ms)),ms);a.set_xticks(range(6),bands,fontsize=8);a.set_title(title)
    for i,j in np.ndindex(z.shape):a.text(j,i,f'{z[i,j]:.1f}',ha='center',va='center',color='white' if z[i,j]>47 else ink)
    a.set_xlabel('Active torsions')
note='Apex, Apex+, GNINA and RL++ pool three seeds. Blind docking uses seed 20261202. Boltz-2 uses the highest-confidence model. 9GC7 has no torsion count.'
a,b=page('S2    |    Joint success by active torsions (%)',note)
heat(a,pocket,'Known pocket');heat(b,no_box,'Without a supplied box');done('FigS2')
a,b=page('S3    |    Time to recovery on the CPU panel','TRUBA, all 1,396 paired complexes. Each step counts a returned success by the indicated time.')
timeline(a,'top1');timeline(b,'top1_pb22');a.set_title('Top1');b.set_title('Joint');done('FigS3')
a,b=page('S4    |    Recovery by ligand flexibility',note)
for ax,methods,title in [(a,pocket,'Known pocket'),(b,no_box,'Without a supplied box')]:
    for j,m in enumerate(methods):
        for k,marker in [(0,'o'),(1,'s')]:
            ax.plot(np.arange(6)+(j-2)*.06,[pct([r[k] for r in banded(m,i)]) for i in range(6)],marker=marker,
                    label=m if k==0 else None,color=colors[j],ls='',mfc=colors[j] if k==0 else 'white',ms=5)
    ax.set_xticks(range(6),bands,fontsize=8);ax.set(ylim=(0,106),xlabel='Active torsions',ylabel='Success (%)')
    ax.set_title(title);ax.legend(frameon=False,fontsize=8,ncol=3,loc='upper left')
done('FigS4')
a,b=page('S5    |    Matched single-run comparisons','Seed 20261201, 1,396 complexes. Boltz-2 used reference-selected chains and MSAs. Missing poses count as failures. RMSD uses the receptor frame.')
for ax,source,x,ylabel,title in [(a,'TOC-torsion-success','band','Top1 success (%)','Active torsions'),(b,'TOC-RMSD-curves','threshold_A','Cumulative recovery (%)','RMSD threshold (Å)')]:
    for i,m in enumerate(['GNINA 32/132','Apex','Apex+','Boltz-2']):
        v=[r for r in src(source) if r['method']==m]
        if v:ax.plot([r[x] if x=='band' else float(r[x]) for r in v],[float(r['success_pct']) for r in v],label=m,color=colors[i],marker='o' if x=='band' else None)
    ax.legend(frameon=False,loc='lower right',fontsize=9);ax.set(ylim=(0,100),ylabel=ylabel,xlabel=title)
    ax.set_title(title)
done('FigS5')
book.close()
print('Wrote results/figures.pdf and eight PNG files.')

