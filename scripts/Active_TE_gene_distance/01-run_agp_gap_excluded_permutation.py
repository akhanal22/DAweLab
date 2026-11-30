#!/usr/bin/env python3
"""Chromosome-aware J702 enrichment test excluding RagTag AGP U gaps.

This implementation embeds gap coordinates from the AGP supplied 2026-11-17.
It excludes scaffold U gaps, NOT unknown internal Ns in W contigs.
Uses 10,000 Monte Carlo replicates of Bernoulli/binomial overlap outcomes;
this is mathematically equivalent to independently sampling uniform valid
interval starts, given each observed width and chromosome.
"""
import argparse, gzip
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

LENS=dict(zip([f'chr{i}_RagTag' for i in range(1,11)], [309250393,244670983,238133467,250364173,229417621,185128220,209628844,203806315,169206907,152505778]))
# 1-based inclusive AGP U intervals, deduplicated chr8 pasted duplicate.
AGP_GAPS={
1:[(227737471,227737570),(227833316,227833415),(251533638,251533737),(256911578,256911677)],
2:[(1010499,1010598),(196563057,196563156),(196842210,196842309)],
3:[(27523808,27523907),(238064820,238064919)],
4:[(2206131,2206230),(15198572,15198671),(17379673,17379772),(17613298,17613397)],
5:[(180583831,180583930),(204240786,204240885)],
6:[(9432332,9432431),(16775056,16775155),(17398907,17399006),(101805814,101805913),(179187233,179187332)],
7:[],
8:[(11111780,11111879),(147545171,147545270),(173693292,173693391)],
9:[(132336276,132336375),(143248660,143248759),(152854852,152854951),(160922513,160922612),(164659442,164659541)],
10:[]}
FNS={'CDS':'CDS.bed','UTR':'UTR.bed','Intron':'intron.bed','Intergenic':'intergenic.bed'}
CATS=['SNVs','Indels','Validated SVs','Active TEs']
SAMPLES=['B73D1','B73D2','B73D4','B73D7c','B73D10']

def merge(v):
    out=[]
    for a,b in sorted((int(a),int(b)) for a,b in v if b>a):
        if out and a<=out[-1][1]:out[-1][1]=max(b,out[-1][1])
        else:out.append([a,b])
    return [(a,b) for a,b in out]

def non_gap_intervals(chrom):
    n=LENS[chrom]; gaps=merge((a-1,b) for a,b in AGP_GAPS[int(chrom.split('_')[0][3:])])
    last=0;good=[]
    for a,b in gaps:
        if last<a:good.append((last,a))
        last=b
    if last<n:good.append((last,n))
    return good,gaps

def bp_intersection(v,w):
    i=j=0;total=0
    while i<len(v) and j<len(w):
        a,b=v[i];c,d=w[j];total+=max(0,min(b,d)-max(a,c))
        if b<=d:i+=1
        else:j+=1
    return total

def fast_hit_probability(feature_intervals, allowed, width):
    """Exact probability via union of expanded hits and non-gap allowed starts."""
    if not feature_intervals or not allowed:return 0.
    aa=np.fromiter((s for s,e in feature_intervals),dtype=np.int64)
    bb=np.fromiter((e for s,e in feature_intervals),dtype=np.int64)
    starts=aa-width+1
    previous=np.r_[np.iinfo(np.int64).min,np.maximum.accumulate(bb)[:-1]]
    left=np.maximum(starts,previous)
    right=bb
    mask=right>left
    left=left[mask];right=right[mask]
    al=np.array(allowed,dtype=np.int64)
    a=al[:,0];b=al[:,1]
    cumul=np.r_[0,np.cumsum(b-a)]
    def measure(x):
        j=np.searchsorted(a,x,side='right')-1
        valid=j>=0
        j=np.maximum(j,0)
        return np.where(valid,cumul[j]+np.minimum(np.maximum(x-a[j],0),b[j]-a[j]),0)
    return float(np.sum(measure(right)-measure(left))/cumul[-1])

def point_overlap(v,s,e):
    from bisect import bisect_left
    j=bisect_left(v,(e,-1))-1
    return j>=0 and v[j][1]>s

def load_events(root):
    events=defaultdict(list)
    for fn,cat in [('private_biallelic_snps.exactly_one_line.chr1-10.vcf.gz','SNVs'),('private_biallelic_indels.all_sizes.exactly_one_line.chr1-10.vcf.gz','Indels')]:
        with gzip.open(root/fn,'rt') as fh:
            for line in fh:
                if line.startswith('##'):continue
                if line.startswith('#CHROM'):
                    samples=line.rstrip().split('\t')[9:];continue
                a=line.rstrip().split('\t');chrom=a[0]
                if chrom not in LENS:continue
                pos=int(a[1]);ref=a[3];alt=a[4]
                if cat=='Indels':
                    delta=len(alt)-len(ref)
                    if not 1<=abs(delta)<=50:continue
                    s,e=(pos,pos+len(ref)-1) if delta<0 else (pos-1,pos)
                else:s,e=pos-1,pos
                for sample,gt in zip(samples,a[9:]):
                    alleles=gt.split(':',1)[0].replace('|','/').split('/')
                    if any(x not in ('0','.') for x in alleles):
                        events[cat].append((sample,chrom,s,e,a[2]));break
    for kind,filename in [('INS','insertion_validation_with_cigar_with500kbfilteredvcfagainstj702.tsv'),('DEL','deletion_validation_withcigar_for500kbfilteredvcfagainstj702.tsv')]:
        df=pd.read_csv(root/filename,sep='\t')
        flags=['own_start_pass','own_end_pass','j702_junction_pass'] if kind=='INS' else ['own_junction_pass','j702_start_pass','j702_end_pass']
        dep='own_depth_ratio' if kind=='INS' else 'j702_depth_ratio'
        df=df[df[flags].eq('PASS').all(axis=1)&df[dep].ge(.70)]
        for row in df.itertuples(index=False):
            sample=row.sample.replace('B73D7c1','B73D7c');pos=int(row.pos)
            s,e=(pos-1,pos) if kind=='INS' else (pos-1,int(row.end))
            if row.chrom in LENS:events['Validated SVs'].append((sample,row.chrom,s,e,row.id))
    df=pd.read_csv(root/'active_TE_J702_reference_insertion_sites.tsv',sep='\t')
    for row in df.itertuples(index=False):
        chrom=str(row.chrom)
        if '_RagTag' not in chrom:chrom='chr'+chrom.replace('chr','')+'_RagTag'
        pos=int(row.J702_insertion_POS_1based)
        if chrom in LENS:events['Active TEs'].append((row.MA_line,chrom,pos-1,pos,row.TE_insertion_ID))
    return events

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--input-dir',default='.')
    parser.add_argument('--permutations',type=int,default=10000)
    parser.add_argument('--seed',type=int,default=20261117)
    args=parser.parse_args();root=Path(args.input_dir);rng=np.random.default_rng(args.seed)
    nonN={};gaps={}
    for c in LENS:nonN[c],gaps[c]=non_gap_intervals(c)
    with open(root/'J702_RagTag_AGP_U_gaps_0based.bed','w') as fh:
        for c in LENS:
            for a,b in gaps[c]:fh.write(f'{c}\t{a}\t{b}\n')
    with open(root/'J702_chr1-10_AGP_non_gap_allowed.bed','w') as fh:
        for c in LENS:
            for a,b in nonN[c]:fh.write(f'{c}\t{a}\t{b}\n')
    print('Gaps',sum(len(v) for v in gaps.values()),'gap bp',sum(b-a for v in gaps.values() for a,b in v),'non-gap bp',sum(b-a for v in nonN.values() for a,b in v),flush=True)
    bed={f:{} for f in FNS}
    for f,fn in FNS.items():
        vals=defaultdict(list)
        for line in open(root/fn):
            a=line.split()
            if len(a)>=3 and a[0] in LENS:vals[a[0]].append((int(a[1]),int(a[2])))
        for c in LENS:bed[f][c]=merge(vals[c])
    events=load_events(root)
    results=[];perline=[];excluded=[]
    for category in CATS:
        group=events[category];pool=defaultdict(list)
        for sample,c,s,e,vid in group:
            if any(s<b and a<e for a,b in gaps[c]):
                excluded.append(dict(category=category,MA_line=sample,chrom=c,start=s,end=e,variant_id=vid,reason='overlaps_AGP_U_gap'))
                continue
            pool[(sample,c)].append((s,e,vid))
        sims={f:np.zeros(args.permutations,dtype=np.int32) for f in FNS}
        obs_total=defaultdict(int)
        for (sample,c),ints in pool.items():
            for f in FNS:
                n=sum(point_overlap(bed[f][c],s,e) for s,e,_ in ints)
                obs_total[f]+=n
                perline.append(dict(category=category,MA_line=sample,chrom=c,feature=f,observed=n,total=len(ints)))
            widths,counts=np.unique([e-s for s,e,_ in ints],return_counts=True)
            for width,count in zip(widths,counts):
                width=int(width);count=int(count)
                allowed=[(a,b-width+1) for a,b in nonN[c] if b-a>=width]
                denom=sum(b-a for a,b in allowed)
                if denom<=0:raise ValueError(f'No non-gap placement for {c}, width {width}')
                for f in FNS:
                    probability=fast_hit_probability(bed[f][c],allowed,width)
                    sims[f]+=rng.binomial(count,probability,size=args.permutations)
                    expected=count*probability
                    perline[-4+list(FNS).index(f)]['expected']=perline[-4+list(FNS).index(f)].get('expected',0)+expected
        for f in FNS:
            x=sims[f];k=obs_total[f];mu=x.mean()
            p_hi=(1+(x>=k).sum())/(args.permutations+1)
            p_lo=(1+(x<=k).sum())/(args.permutations+1)
            results.append(dict(category=category,feature=f,total_variants=sum(len(v) for v in pool.values()),observed=k,expected_mean=float(mu),fold_enrichment=k/mu if mu else float('nan'),expected_95lo=float(np.quantile(x,.025)),expected_95hi=float(np.quantile(x,.975)),p_enrichment=p_hi,p_depletion=p_lo,p_two_sided=min(1,2*min(p_hi,p_lo)),direction='enriched' if k>mu else 'depleted'))
        print(category,len(group),'retained',sum(len(v) for v in pool.values()),'observed',dict(obs_total),'expected',{f:round(sims[f].mean(),3) for f in FNS},flush=True)
    res=pd.DataFrame(results);res['q_BH_all_16']=multipletests(res.p_two_sided,method='fdr_bh')[1]
    res.to_csv(root/'j702_AGP_gap_excluded_permutation_results.tsv',sep='\t',index=False)
    pd.DataFrame(perline).to_csv(root/'j702_AGP_gap_excluded_observed_per_line_chr.tsv',sep='\t',index=False)
    pd.DataFrame(excluded,columns=['category','MA_line','chrom','start','end','variant_id','reason']).to_csv(root/'j702_AGP_gap_overlapping_observed_variants.tsv',sep='\t',index=False)
    indiv=[]
    for (cat,sample,f),g in pd.DataFrame(perline).groupby(['category','MA_line','feature']):
        obs=int(g.observed.sum());exp=float(g.expected.sum())
        indiv.append(dict(category=cat,MA_line=sample,feature=f,observed=obs,expected=exp,fold_enrichment=obs/exp if exp else np.nan))
    idf=pd.DataFrame(indiv);idf.to_csv(root/'j702_AGP_gap_excluded_individual_enrichments.tsv',sep='\t',index=False)
    # Draw same 4x4 bar arrangement, smaller individual dots, leave labels clear
    fig,ax=plt.subplots(figsize=(15.8,8.25));features=list(FNS);cats=CATS
    colors=['#2c7fb8','#e66101','#009e73','#93a3b2'];centers=np.arange(4)*1.9;w=.25;top=0
    for i,cat in enumerate(cats):
        for j,f in enumerate(features):
            xpos=centers[i]+(j-1.5)*w
            r=res[(res.category==cat)&(res.feature==f)].iloc[0]
            z=idf[(idf.category==cat)&(idf.feature==f)].set_index('MA_line').loc[SAMPLES]
            vals=z.fold_enrichment.to_numpy(dtype=float)
            avg=vals.mean();ci=t.ppf(.975,4)*vals.std(ddof=1)/np.sqrt(5)
            top=max(top,avg+ci,max(vals),r.fold_enrichment)
            ax.bar(xpos,r.fold_enrichment,color=colors[j],width=w*.92,zorder=2)
            ax.errorbar(xpos,avg,yerr=ci,fmt='none',ecolor='#161616',elinewidth=1.5,capsize=6,capthick=1.5,zorder=4,clip_on=False)
            ax.scatter(xpos+np.linspace(-.07,.07,5),vals,color='#151515',s=10,edgecolor='white',linewidth=.25,zorder=5)
            ax.annotate(f'{r.fold_enrichment:.2f}',(xpos,r.fold_enrichment),xytext=(6,5),textcoords='offset points',ha='left',fontsize=8.5,zorder=8)
            if r.q_BH_all_16<.05:ax.text(xpos,r.fold_enrichment+.65,'*',ha='center',fontsize=10,zorder=7)
    ax.axhline(1,color='#666',ls='--',lw=1)
    ax.set_ylim(0,max(36,top*1.12));ax.set_ylabel('Observed / expected fold enrichment')
    labels=['SNVs','Indels (1–50 bp)','Validated SVs (>50 bp)','Active TE insertions']
    ax.set_xticks(centers,[f'{name}\nn = {int(res[res.category==cat].total_variants.iloc[0]):,}' for name,cat in zip(labels,cats)])
    ax.set_title('J702 enrichment relative to AGP-gap-excluded genomic null',fontsize=15,pad=37)
    ax.legend([Patch(facecolor=c) for c in colors],features,ncol=4,loc='upper center',bbox_to_anchor=(.5,1.075),frameon=False)
    ax.grid(axis='y',alpha=.13);ax.set_axisbelow(True);ax.spines[['top','right']].set_visible(False)
    fig.text(.5,.07,'Bars: pooled observed/expected | Small dots: individual MA lines | Error bars: 95% t CI of line means',ha='center',fontsize=9)
    fig.text(.5,.049,'* q < 0.05 (10,000 randomized null replicates; BH across 16 tests) | AGP U gaps excluded; deletion intervals preserved',ha='center',fontsize=8.7)
    fig.text(.5,.029,'Chromosomes 1–10 only. Excludes AGP U gaps (2,800 bp); unannotated internal N runs and noncallable regions not excluded.',ha='center',fontsize=8.2)
    fig.tight_layout(rect=[0,.11,1,.94])
    for ext in ['png','pdf']:
        fig.savefig(root/f'j702_AGP_gap_excluded_enrichment_five_line_dots.{ext}',dpi=320)
    plt.close(fig)
    print(res[['category','feature','observed','expected_mean','fold_enrichment','p_two_sided','q_BH_all_16']].to_string(index=False))
    print('Excluded observed events:',len(excluded))

if __name__=='__main__':main()
