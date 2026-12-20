#!/usr/bin/env python
"""v1.4.0: eight report-only 300 DPI figures, preserving research data and poses.

Run prepare_structure_assets.py in an existing RDKit environment first. This renderer
uses ordinary CPU Matplotlib; no model inference, docking or geometry optimization.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.ticker import FormatStrFormatter
import numpy as np
import pandas as pd
from PIL import Image, ImageOps, ImageDraw
from build_rep8_table import REP8_ORDER, REP8_META, find_repo_root
from report_support import MASTER, STAGING, guard_output, read_json, sha256, pq

NAMES = ['pipeline_overview_funnel','admet_core6_distributions','admet_cns_alignment_balanced',
         'chembl185_docking_landscape','reinvent4_chemspace_and_scaffolds',
         'stage_comparison_and_effect_sizes','chembl_rep4_structures_and_poses','denovo_rep4_structures_and_poses']
BLUE, ORANGE, TEAL, GREY = '#2563EB','#D97706','#0F766E','#64748B'


def configure_style():
    plt.rcParams.update({'font.family':['Malgun Gothic','DejaVu Sans'],'axes.unicode_minus':False,
                         'font.size':8.5,'axes.titlesize':9,'axes.labelsize':8.5,
                         'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':7.5,
                         'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white'})


def finish(fig, out, n):
    p=out/f'fig_{n:02}_{NAMES[n-1]}.png'
    fig.savefig(p,dpi=300,facecolor='white');plt.close(fig)
    return p


def make_fig1(repo,out):
    fig,ax=plt.subplots(figsize=(6.5,5.1));fig.subplots_adjust(.02,.03,.98,.97)
    ax.set(xlim=(0,10),ylim=(0,10));ax.axis('off')
    lanes=[('ChEMBL 37 가상 스크리닝',BLUE,[
        '원시 구조 2,897,819행 → Ro5 통과 2,501,910종',
        '3-GNN 합의·벤치마크 중복 제외 → 419,865종',
        'ADMET 공통 필수 21,724종 → Tier 1 4,367종',
        '5HU1 전수 도킹 → 4DJV 교차도킹 대상 306종',
        '최종 185종 = 핵심 43 + 확장 142']),
        ('REINVENT4 화학 공간 확장',TEAL,[
        'A: 핵심 43종 / B: 입력 180종 / C: 전이 153종·검증 27종',
        '비교 DB 범위 내 중복 없는 생성 구조 25,795종',
        '동일 GNN·ADMET 기준 재선별 → Tier 1 2,758종',
        '5HU1 전수 도킹 → 4DJV 교차도킹 대상 601종',
        '최종 462종 = 핵심 103 + 확장 359'])]
    for x,(title,col,texts) in zip([.15,5.15],lanes):
        ax.text(x+2.35,9.65,title,ha='center',weight='bold',color=col,fontsize=10)
        for i,text in enumerate(texts):
            y=8.25-i*1.25
            ax.add_patch(FancyBboxPatch((x,y-.40),4.7,.86,boxstyle='round,pad=.06',facecolor='#F1F5F9',edgecolor=col,lw=.9))
            # Explicit line breaks prevent illegibly tiny wide-box text.
            display=text.replace(' → ','\n→ ').replace(' / B:', '\nB:').replace(' / C:', ' / C:')
            ax.text(x+2.35,y+.03,display,ha='center',va='center',fontsize=8)
            if i<4:ax.annotate('',(x+2.35,y-.82),(x+2.35,y-.45),arrowprops={'arrowstyle':'->','color':col})
    ax.text(5,2.45,'ChEMBL 선별 구조를 활용한 생성 전략별 확장',ha='center',color=TEAL,fontsize=8.5)
    ax.plot([4.94,5.0,5.0],[3.25,3.25,8.25],color=TEAL,lw=1.1)
    ax.annotate('',(5.12,8.25),(5.0,8.25),arrowprops={'arrowstyle':'->','color':TEAL})
    ax.add_patch(FancyBboxPatch((.3,.45),9.4,1.35,boxstyle='round,pad=.12',facecolor='#FFFBEB',edgecolor=ORANGE))
    ax.text(5,1.35,'최종 647종  |  핵심 C1 146종 · 확장 C2 501종',ha='center',weight='bold',fontsize=10)
    ax.text(5,.86,'조사 DB 내 BACE1 활성 기록 미확인 645종 + 기존 활성 2종\n고유 골격 146 → 318개 (+172개, 117.8%)',ha='center',fontsize=8.5)
    return finish(fig,out,1)


def make_fig2(repo,out):
    df=pd.read_csv(repo/'experiment/admet_52_distribution_analysis/admet_52_descriptive_stats_7cohorts.tsv',sep='\t')
    criteria=read_json(repo/'experiment/bace_admet_tier_selection_summary.json')['criteria_final']
    cohorts=['DrugBank_2845','CNS_388','BACE1_419865','ADMET_21724','Tier1_4367','Final_185','Core_43']
    labels=['승인 약물 2,845','CNS 약물 388','BACE1 풀 419,865','필수 통과 21,724','Tier 1 4,367','최종 185','핵심 43']
    specs=[('BBB_Martins','BBB 예측 점수',criteria['mandatory_all_qualified']['BBB_Martins_min_exact'],'≥0.752'),
           ('AMES','AMES 예측 점수',criteria['mandatory_all_qualified']['AMES_max_exclusive_exact'],'<0.481'),
           ('hERG','hERG 저해 예측 점수',criteria['tier1_additional_criteria']['hERG_max_exclusive_exact'],'<0.739'),
           ('DILI','DILI 예측 점수',.5,'경고 ≥0.50'),('Caco2_Wang','Caco-2 [log10(cm/s)]',-5.15,'≥−5.15'),('QED','약물 유사성 QED',.5,'≥0.50')]
    fig,axes=plt.subplots(2,3,figsize=(6.5,4.9));fig.subplots_adjust(left=.18,right=.98,bottom=.18,top=.90,wspace=.26,hspace=.53)
    for j,(ax,(ep,title,cut,lab)) in enumerate(zip(axes.flat,specs)):
        for i,key in enumerate(cohorts):
            r=df[(df.endpoint==ep)&(df.cohort==key)].iloc[0];y=6-i;col=[GREY,TEAL,'#60A5FA',BLUE,'#7C3AED',ORANGE,'#DC2626'][i]
            ax.plot([r.p10,r.p90],[y,y],color=col,lw=1)
            ax.plot([r.p25,r.p75],[y,y],color=col,lw=5,alpha=.45)
            ax.scatter(r['median'],y,c=col,s=13,zorder=3)
        ax.axvline(cut,color='#DC2626',lw=1,ls='--');ax.set_title(title+'\n'+lab,pad=6)
        if ep=='hERG':
            ax.set_title(title+'\nTier 1 선별: <0.739',pad=6)
            ax.lines[-1].set_label('선별 상한 0.739 (점선)')
            ax.axvline(.5,color=ORANGE,ls=':',lw=1.2,label='경고 ≥0.50 (촘촘한 점선)')
            fig.legend(*ax.get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.045),ncols=2,fontsize=7,frameon=False)
        ax.set(yticks=range(6,-1,-1),ylim=(-.6,6.6));ax.set_yticklabels(labels if j%3==0 else [])
        ax.grid(axis='x',ls=':',alpha=.4)
        if ep!='Caco2_Wang':ax.set_xlim(-.03,1.03);ax.set_xticks([0,.5,1])
    fig.text(.5,.015,'선: P10–P90 · 굵은 선: P25–P75 · 점: 중앙값',ha='center',fontsize=8)
    return finish(fig,out,2)


def make_fig3(repo,out):
    root=repo/'experiment/admet_52_distribution_analysis'
    j=read_json(root/'admet_52_analysis_summary.json');df=pd.read_csv(root/'admet_52_filtering_shifts_and_boundaries.tsv',sep='\t')
    df['delta']=df.KS_Final185_vs_CNS388-df.KS_BACE1_vs_CNS388
    labels={'SR-MMP':'미토콘드리아 막전위','QED':'약물 유사성','NR-Aromatase':'아로마타제 저해','SR-ARE':'산화 스트레스 반응','SR-p53':'DNA 손상 반응','SR-HSE':'열충격 반응','Lipinski':'Lipinski 규칙 충족','NR-AR-LBD':'안드로겐 수용체','BRENK_alert':'BRENK 구조 경고','CYP2D6_Veith':'CYP2D6 대사 저해','LD50_Zhu':'급성 경구 독성','CYP2C9_Substrate_CarbonMangels':'CYP2C9 기질','Carcinogens_Lagunin':'발암성','hERG':'hERG 저해','Skin_Reaction':'피부 과민성','CYP2D6_Substrate_CarbonMangels':'CYP2D6 기질'}
    fig,(a,b)=plt.subplots(1,2,figsize=(6.5,4.5),gridspec_kw={'width_ratios':[1,1.5]});fig.subplots_adjust(left=.10,right=.96,bottom=.2,top=.91,wspace=.9)
    ks=j['cns_alignment_overview']['mean_KS_vs_CNS388_across_52_endpoints'];keys=['BACE1_419865','ADMET_21724','Tier1_4367','Final_185','Core_43'];ys=[ks[k] for k in keys]
    a.plot(range(5),ys,'o-',c=BLUE);a.set_xticks(range(5),['BACE1','필수','Tier 1','최종','핵심'],rotation=45)
    for x,y in enumerate(ys):a.annotate(f'{y:.3f}',(x,y),(0,7),textcoords='offset points',ha='center',fontsize=8)
    a.set(ylim=(.25,.44),ylabel='52항목 평균 KS 거리',title='A. 단계별 분포 거리');a.grid(axis='y',ls=':',alpha=.5)
    sub=pd.concat([df.nsmallest(8,'delta'),df.nlargest(8,'delta').iloc[::-1]])
    b.barh(range(16),sub.delta,color=[TEAL if v<0 else ORANGE for v in sub.delta]);b.set_yticks(range(16),[labels.get(k,k) for k in sub.endpoint]);b.invert_yaxis();b.axvline(0,c=GREY,lw=.8);b.axhline(7.5,c=GREY,ls=':')
    b.set(xlim=(-.6,.43),xlabel='ΔKS (최종185 − BACE1 풀)',title='B. 변화가 큰 항목 각 8개')
    fig.text(.5,.03,'음수: 분포 유사성 증가 (전체 33항목) · 양수/0: 미증가 (19항목)\nKS는 누적분포 사이 최대 간격이며 약효·독성의 개선량이 아니다.',ha='center',fontsize=8)
    return finish(fig,out,3)


def make_fig4(repo,out):
    u=pd.read_csv(repo/'experiment/tier1_crossdock_4DJV/tier1_union306_5HU1_vs_4DJV_comparison.tsv.gz',sep='\t')
    d=pd.read_csv(repo/'experiment/final_candidates_optionC/final_candidates_optionC_185.tsv',sep='\t')
    fig,(a,b)=plt.subplots(1,2,figsize=(6.5,3.65));fig.subplots_adjust(left=.09,right=.98,bottom=.22,top=.9,wspace=.36)
    missing=u[~u.chembl_id.isin(d.chembl_id)];a.scatter(missing.docking_CNNaffinity,missing.dock4djv_CNNaffinity,c='#CBD5E1',s=10,label=f'미선정 {len(missing)}')
    resc=d.final_subtier.str.contains('Rescued');core=d.final_tier.eq('Tier_C1_Core')
    for subset,col,marker,label in [(d[~core],BLUE,'o','확장 142'),(d[core&~resc],ORANGE,'D','핵심 39'),(d[resc],'#DC2626','*','개방형 보완 4')]:
        a.scatter(subset.docking_CNNaffinity,subset.dock4djv_CNNaffinity,c=col,s=17,marker=marker,label=label)
        b.scatter(subset.LLE_CNN_5HU1,subset.hERG,c=col,s=17,marker=marker)
    a.axvline(7.0073,c=BLUE,ls='--',lw=.8);a.axhline(6.7674,c=TEAL,ls='--',lw=.8)
    a.set(xlabel='5HU1 CNNaffinity (기준 7.01)',ylabel='4DJV CNNaffinity (기준 6.77)',title='A. 교차도킹 대상 306종');a.legend(loc='lower left',fontsize=7)
    b.axhline(.5,c=ORANGE,ls=':',label='경고 0.50');b.axhline(.7394779920578003,c='#DC2626',ls='--',label='Tier 1 상한 0.739')
    b.set(xlabel='5HU1 기반 LLE',ylabel='hERG 저해 예측 점수',title='B. 최종 후보 185종');b.legend(loc='lower right',fontsize=7)
    for ax in (a,b):ax.grid(ls=':',alpha=.35)
    alerts=int((d.hERG>=.5).sum())
    fig.text(.5,.025,f'LLE = 5HU1 CNNaffinity − logP · hERG 경고 {alerts}/185 ({alerts/185*100:.1f}%)\n도킹은 계산 평가이며 예측 경고 비율은 실측 독성률이 아니다.',ha='center',fontsize=7.5)
    return finish(fig,out,4)


def make_fig5(repo,out,g):
    d=pd.read_csv(repo/MASTER,sep='\t');xy=np.array(g['pca_xy']);assert d.candidate_id.tolist()==g['input_ids']
    fig,(a,b)=plt.subplots(1,2,figsize=(6.5,3.9));fig.subplots_adjust(left=.1,right=.98,bottom=.34,top=.89,wspace=.4)
    for prefix,col,mk,label in [('ChEMBL',ORANGE,'D','ChEMBL 185'),('A',TEAL,'s','A 132'),('B',BLUE,'o','B 278'),('C','#7C3AED','^','C 52')]:
        mask=d.primary_track.str.startswith(prefix);a.scatter(xy[mask,0],xy[mask,1],c=col,marker=mk,s=9,alpha=.65,label=label)
    ev=np.array(g['explained_variance_ratio'])*100
    a.set(xlabel=f'PC1 ({ev[0]:.1f}%)',ylabel=f'PC2 ({ev[1]:.1f}%)',title='A. Morgan 지문의 PCA');a.legend(fontsize=7)
    ch=set(d[d.source_cohort.eq('ChEMBL37_VS')].murcko_scaffold_nonisomeric.dropna());dn=set(d[~d.source_cohort.eq('ChEMBL37_VS')].murcko_scaffold_nonisomeric.dropna())
    assert (len(ch),len(dn),len(ch&dn),len(ch|dn))==(146,240,68,318)
    b.bar([0,1,2],[146,68,146],color=ORANGE,label='ChEMBL과 공유/기준')
    b.bar([0,1,2],[0,172,172],bottom=[146,68,146],color=TEAL,label='ChEMBL185에 없는 골격')
    for x,n in enumerate([146,240,318]):b.text(x,n+8,str(n),ha='center',weight='bold')
    b.text(1,34,'공유 68',ha='center',va='center',color='white',fontsize=7.5)
    b.text(1,154,'추가 172',ha='center',va='center',color='white',fontsize=7.5)
    b.text(2,73,'기준 146',ha='center',va='center',color='white',fontsize=7.5)
    b.text(2,232,'추가 172',ha='center',va='center',color='white',fontsize=7.5)
    b.set(xticks=[0,1,2],xticklabels=['ChEMBL\n185종','생성\n462종','통합\n647종'],ylim=(0,370),ylabel='고유 골격 수',title='B. 146 → 318 (+117.8%)')
    b.text(.5,.96,'통합 C1: 86골격\nC1 ChEMBL40 대비 +46',transform=b.transAxes,ha='center',va='top',fontsize=7.5)
    fig.text(.5,.035,'점 하나는 한 분자 · A/B 동시 소속 7종은 주 트랙 A에 배정\n배타적 집계 A132/B278/C52; 중복 허용 A132/B285/C52 (소속 합계469)\n주 트랙은 라벨 정렬 규칙이며 성능 순위가 아니다.\n반경2/2048비트 지문 PCA: 두 축 설명력 14.6%, 겹침·분리는 정밀 유사도가 아님\nPCA만으로 신규성·약물성을 입증하지 않음 · 신규172골격 기준: ChEMBL185',ha='center',fontsize=7.4)
    return finish(fig,out,5)


def make_fig6(repo,out):
    d=pd.read_csv(repo/MASTER,sep='\t');root=repo/'experiment/final_audit_remediation/statistics'
    mol=pd.read_csv(root/'stage_matched_effect_sizes_fdr_corrected.tsv',sep='\t');sc=pd.read_csv(root/'scaffold_cluster_adjusted_sensitivity.tsv',sep='\t')
    fig,(a,b)=plt.subplots(1,2,figsize=(6.5,4.7),gridspec_kw={'width_ratios':[.85,1.5]});fig.subplots_adjust(left=.09,right=.98,bottom=.24,top=.9,wspace=.85)
    ch=d.source_cohort.eq('ChEMBL37_VS');c1=d.final_tier.eq('Tier_C1_Core')
    arrays=[d[ch].max_2state_CNNaffinity,d[~ch].max_2state_CNNaffinity,d[ch&c1].max_2state_CNNaffinity,d[~ch&c1].max_2state_CNNaffinity]
    bp=a.boxplot(arrays,showfliers=False,patch_artist=True,widths=.55,medianprops={'color':'#111827','linewidth':1.4})
    for patch,c in zip(bp['boxes'],[ORANGE,BLUE,ORANGE,BLUE]):patch.set_facecolor(c);patch.set_alpha(.55)
    for x,values in enumerate(arrays,1):
        median=float(values.median())
        a.annotate(f'{median:.2f}',(x,median),(0,6),textcoords='offset points',ha='center',fontsize=8,weight='bold',bbox={'facecolor':'white','edgecolor':'none','alpha':.85,'pad':1})
    a.set(xticks=[1,2,3,4],xticklabels=['Ch\n185','생성\n462','Ch\n43','생성\n103'],ylabel='두 상태 최대 CNNaffinity',title='A. 분자 단위 분포')
    specs=[('OptionC_Total','max_2state_CNNaffinity','전체 최대 CNNaff'),('OptionC_Total','docking_CNNaffinity','전체 5HU1 CNNaff'),('OptionC_Total','LLE_CNN_5HU1','전체 5HU1 LLE'),('Tier_C1_Core','max_2state_CNNaffinity','C1 최대 CNNaff'),('OptionC_Total','gnn_mean_prob','GNN 평균 (보상)'),('OptionC_Total','BBB_Martins','BBB (보상)'),('OptionC_Total','QED','QED (보상)'),('OptionC_Total','hERG','hERG 저해 (보상)')]
    for i,(stage,met,label) in enumerate(specs):
        r=mol[(mol.stage==stage)&(mol.metric==met)].iloc[0];s=sc[(sc.stage==stage)&(sc.metric==met)&(sc.cluster_agg=='scaffold_median')].iloc[0]
        q1=float(r.q_fdr_within_stage_23);q2=float(s.q_fdr_within_11)
        b.scatter(r.effect_size,i-.13,marker='o',s=25,facecolors=BLUE if q1<.05 else 'white',edgecolors=BLUE)
        b.scatter(s.cliffs_delta,i+.13,marker='s',s=25,facecolors=TEAL if q2<.05 else 'white',edgecolors=TEAL)
        b.text(.39,i,f'{pq(q1)} / {pq(q2)}',va='center',fontsize=7)
    b.axvline(0,c=GREY,lw=.8);b.axhline(3.5,c=GREY,ls=':');b.set(yticks=range(8),yticklabels=[s[2] for s in specs],xlim=(-.05,.99),xticks=[0,.15,.3],xlabel="Cliff's δ",title='B. 분자○ / 골격 중앙값□');b.invert_yaxis()
    fig.text(.5,.065,'오른쪽 수치: 분자 BH q23 / 골격 중앙값 BH q11 · 채운 점: q<0.05\n양의 δ는 생성군 값이 큰 방향 (hERG까지 우위를 뜻하지 않음)\n박스 안 선·왼쪽 수치: 중앙값 · 박스: 사분위·수염: 1.5 IQR 내 최솟값/최댓값\n이상점 생략 · 두 분석을 잇는 신뢰구간은 표시하지 않음',ha='center',fontsize=7.5)
    return finish(fig,out,6)


def receptor(path):
    atoms=[]
    for line in path.read_text(encoding='utf-8').splitlines():
        if line.startswith('ATOM'):
            atoms.append((line[12:16].strip(),int(line[22:26]),np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])]),line[21:22]))
    asp={}
    for n in (93,289):
        pts={name:p for name,res,p,chain in atoms if res==n and name in ('CG','OD1','OD2')}
        if set(pts)!={'CG','OD1','OD2'}:raise ValueError(f'Asp{n} missing/ambiguous')
        asp[n]=pts
    return atoms,asp


def contact(pose,asp):
    pts=np.array(pose['coordinates']);mask=np.isin(pose['atomic_numbers'],[7,8])
    if not mask.any():raise ValueError('No N/O ligand atom')
    polar=pts[mask];oxy=np.array([asp['OD1'],asp['OD2']]);ds=np.linalg.norm(polar[:,None,:]-oxy[None,:,:],axis=2)
    i,j=np.unravel_index(np.argmin(ds),ds.shape)
    return float(ds[i,j]),polar[i],oxy[j]


def draw_pose(ax,pose,rec,col):
    atoms,asp=rec;pts=np.array(pose['coordinates']);center=pts.mean(0)
    # Actual receptor backbone within 12 A of this fixed ligand; no synthetic pocket.
    ca=[(n,p,chain) for name,n,p,chain in atoms if name=='CA']
    for (n,p,c),(n2,p2,c2) in zip(ca,ca[1:]):
        if c==c2 and n2==n+1 and min(np.linalg.norm(p-center),np.linalg.norm(p2-center))<12:
            ax.plot(*np.array([p,p2]).T,c='#CBD5E1',lw=1.2,alpha=.8)
    for i,j in pose['bonds']:ax.plot(*pts[[i,j]].T,c=col,lw=1.5)
    for z,color in [(7,BLUE),(8,'#DC2626')]:
        subset=pts[np.array(pose['atomic_numbers'])==z]
        if len(subset):ax.scatter(*subset.T,c=color,s=10)
    values=[]
    for n in (93,289):
        q=asp[n];tri=np.array([q['OD1'],q['CG'],q['OD2']]);ax.plot(*tri.T,c='#991B1B',lw=2)
        distance,p,o=contact(pose,q);values.append(distance)
        if distance<=3.5:ax.plot(*np.array([p,o]).T,c=TEAL,ls='--',lw=1.1)
        ax.text(*q['CG'],f'  Asp{n}',fontsize=7.5,color='#7F1D1D')
    span=max(np.ptp(pts,axis=0).max()/2+2,6)
    for setter,c in zip([ax.set_xlim,ax.set_ylim,ax.set_zlim],center):setter(c-span,c+span)
    ax.set_box_aspect((1,1,1));ax.view_init(elev=24,azim=42);ax.set_axis_off()
    ax.text2D(.5,.02,f'Asp93 {values[0]:.2f} Å / Asp289 {values[1]:.2f} Å',transform=ax.transAxes,ha='center',fontsize=8)
    return values


def make_plate(repo,out,g,assets,n,ids):
    recs=[receptor(repo/'experiment/docking_prep/receptors'/name) for name in ['5HU1_ASP93m_ASP289H.pdb','4DJV_aligned_ASP93H_ASP289m.pdb']]
    fig=plt.figure(figsize=(6.5,9.5));gs=fig.add_gridspec(4,3,left=.015,right=.99,bottom=.055,top=.965,wspace=.015,hspace=.2,width_ratios=[1.05,1,1])
    distances={}
    for row,cid in enumerate(ids):
        ax=fig.add_subplot(gs[row,0]);ax.imshow(Image.open(assets/f'{cid}_2d.png'));ax.axis('off');ax.set_title(cid,loc='left',fontsize=9,weight='bold')
        reason=REP8_META[cid]['reason'].replace('·','\n',1)
        ax.text(.5,-.025,reason,transform=ax.transAxes,ha='center',va='top',fontsize=7.4,linespacing=1.2,color=GREY)
        distances[cid]={}
        for j,state in enumerate(['5HU1','4DJV']):
            ax=fig.add_subplot(gs[row,j+1],projection='3d')
            ds=draw_pose(ax,g['poses'][state][cid],recs[j],[BLUE,ORANGE][j]);distances[cid][state]=ds
            ax.set_title(('폐쇄형 5HU1' if j==0 else '개방형 4DJV'),color=[BLUE,ORANGE][j],fontsize=9,pad=-3)
    fig.text(.5,.012,'회색: 실제 수용체 Cα 윤곽 · 빨강: 촉매 Asp · 점선: N/O–Asp 산소 ≤3.5 Å\n선정 이유는 고정 대표 목록의 역할 요약이며 새로운 순위 선정 근거가 아니다.',ha='center',fontsize=7.6)
    return finish(fig,out,n),distances


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--repo',type=Path,default=Path.cwd())
    ap.add_argument('--out-dir',type=Path,default=STAGING/'figures');ap.add_argument('--structure-assets',type=Path,default=STAGING/'structure_assets')
    args=ap.parse_args();repo=find_repo_root(args.repo);out=guard_output(args.out_dir,repo);out.mkdir(parents=True,exist_ok=True)
    assets=args.structure_assets.resolve();g=read_json(assets/'geometry.json')
    for rel,h in g['source_sha256'].items():
        if sha256(repo/rel)!=h:raise ValueError(f'Structure source changed: {rel}')
    configure_style();generated=[make_fig1(repo,out),make_fig2(repo,out),make_fig3(repo,out),make_fig4(repo,out),make_fig5(repo,out,g),make_fig6(repo,out)]
    distances={}
    for n,ids in [(7,REP8_ORDER[:4]),(8,REP8_ORDER[4:])]:
        p,ds=make_plate(repo,out,g,assets,n,ids);generated.append(p);distances.update(ds)
    catalog=[]
    for n,p in enumerate(generated,1):
        with Image.open(p) as im:catalog.append({'num':n,'path':str(p.relative_to(repo)).replace('\\','/'),'pixels':list(im.size),'dpi':im.info['dpi'],'sha256':sha256(p),'page_mode':'full' if n>=7 else 'inline'})
    source_hashes={**g['source_sha256']}
    for name in ['5HU1_ASP93m_ASP289H.pdb','4DJV_aligned_ASP93H_ASP289m.pdb']:
        rel='experiment/docking_prep/receptors/'+name;source_hashes[rel]=sha256(repo/rel)
    (out/'figure_manifest.json').write_text(json.dumps({'version':'1.4.0','figures':catalog,'pose_distances_N_O_to_Asp_OD':distances,'source_sha256':source_hashes,'structure_runtime':g['rdkit_runtime']},indent=2),encoding='utf-8')
    thumbs=[]
    for p in generated:
        with Image.open(p) as im:
            tile=Image.new('RGB',(720,640),'white');thumb=ImageOps.contain(im.convert('RGB'),(700,600));tile.paste(thumb,((720-thumb.width)//2,30));ImageDraw.Draw(tile).text((12,8),p.name,fill='black');thumbs.append(tile)
    sheet=Image.new('RGB',(1440,2560),'#E2E8F0')
    for i,t in enumerate(thumbs):sheet.paste(t,((i%2)*720,(i//2)*640))
    sheet.save(out/'preview_all8.jpg',quality=92)
    print(json.dumps({'status':'PASS','figures':catalog,'preview':str(out/'preview_all8.jpg')}))


if __name__=='__main__':main()
