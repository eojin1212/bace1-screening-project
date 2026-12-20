"""v1.4.0 report-only contracts. Source values never rounded in storage."""
from __future__ import annotations

import csv
import hashlib
import json
import re
from decimal import Decimal, ROUND_HALF_UP, localcontext
from pathlib import Path

VERSION = "1.4.0"
STAGING = Path("report/preimplementation/v140")
MASTER = "experiment/final_audit_remediation/tables/final_unified_647_candidates_audited.tsv"


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def read_tsv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def guard_output(path, repo):
    """Reject preserved source/report paths, including aliases resolved via symlinks."""
    p, root = Path(path).resolve(), Path(repo).resolve()
    for folder in ("experiment", "models", "report/versions", "report/figures", "report/input", "report/logs"):
        protected = root / folder
        if p == protected or protected in p.parents:
            raise ValueError(f"Preserved output target: {p}")
    if p.parent == root / "report" and p.name.startswith("final."):
        raise ValueError(f"Preserved submission report: {p}")
    return p


def fixed(value, places):
    d = Decimal(str(value))
    if not d.is_finite():
        raise ValueError(f"Non-finite display value: {value}")
    # Number-grounding also encounters large exact metadata integers. Decimal's
    # default precision28 must not crash a high-precision p/q comparison cache.
    with localcontext() as ctx:
        ctx.prec=max(28,d.adjusted()+max(places,0)+len(d.as_tuple().digits)+4)
        quantized = d.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)
    return f"{quantized:.{places}f}" if places >= 0 else format(quantized, 'f')


def percent(value):
    return fixed(Decimal(str(value)) * 100, 1) + "%"


def percent_points(after, before):
    return fixed((Decimal(str(after))-Decimal(str(before)))*100,1)+'%p'


def pq(value):
    d = Decimal(str(value))
    if not d.is_finite() or not 0 <= d <= 1:
        raise ValueError(f"Invalid p/q: {value}")
    if d == 0:
        return "0 (저장값)"
    # Three significant figures; no misleading zero or 0.050 for a value below .05.
    exponent = d.adjusted()
    places = max(0, 2 - exponent)
    result = fixed(d, places)
    while (d < Decimal('.05')) != (Decimal(result) < Decimal('.05')):
        places += 1
        result = fixed(d, places)
    return f"{d:.2E}".replace("E", "e") if d < Decimal('.001') else result


def table(title, headers, rows, note=""):
    if any(len(r) != len(headers) for r in rows):
        raise ValueError(f"Non-rectangular table: {title}")
    def clean(x):
        return str(x).replace("|", "/").replace("\n", " ")
    lines = [f"**{title}**", "", "| " + " | ".join(headers) + " |",
             "|" + "---|" * len(headers)]
    lines += ["| " + " | ".join(map(clean, r)) + " |" for r in rows]
    return "\n".join(lines) + "\n\n" + (note + "\n\n" if note else "")


def rep8_panels(records):
    """Three compact panels; reasons are descriptive roles, never invented ranks."""
    a, b, c = [], [], []
    for r in records:
        v = r["raw"]
        a.append([r["candidate_id"], r["reason_kr"],
                  " / ".join([fixed(v["mw"], 1), fixed(v["logp"], 2), fixed(v["qed"], 2)]),
                  fixed(v["lle_5hu1"], 2)])
        b.append([r["candidate_id"], fixed(v["cnn_5hu1"], 2), fixed(v["cnn_4djv"], 2),
                  r["asp_5hu1"]["label_kr"], r["asp_4djv"]["label_kr"]])
        c.append([r["candidate_id"], fixed(v["gnn_mean_prob"], 3), f"{r['positive_model_votes']}/3",
                  *[fixed(v[k], 3) for k in ("BBB_Martins", "AMES", "hERG", "DILI")]])
    return (
        table("표 7A. 대표 후보의 역할·물성·예측 기반 효율",
              ["후보 ID", "대표 역할", "MW / logP / QED", "LLE (5HU1)"], a)
        + table("표 7B. 두 수용체 구조의 도킹 점수와 촉매 Asp 근접",
                ["후보 ID", "5HU1 CNNaffinity", "4DJV CNNaffinity", "5HU1 Asp", "4DJV Asp"], b,
                "Asp 근접: 리간드 N/O와 해당 수용체 Asp93·Asp289의 산소 사이 최소거리 ≤3.5 Å. 이중은 두 잔기, 단일은 한 잔기 근접이며 실제 수소결합이나 활성을 입증하지 않는다.")
        + table("표 7C. 주요 모델 예측 점수 비교",
                ["후보 ID", "GNN 평균", "합의", "BBB", "AMES", "hERG", "DILI"], c,
                "GNN·ADMET는 원모델 점수이며 실제 효능·독성 확률과 구분된다. 합의는 모델별 원임계값을 적용한 결과다. LLE = 5HU1 CNNaffinity − logP. hERG 0.50·DILI 0.50은 경고선이며 hERG Tier 1 선별 상한과 다르다.")
    )


def support_tables(repo):
    """Tables 2~6 from SSOT; raw source rows included separately in the contract."""
    repo = Path(repo)
    ext = read_json(repo / "experiment/admet_external_validation/admet_external_validation_summary.json")["endpoints"]
    tier = read_json(repo / "experiment/bace_admet_tier_selection_summary.json")["criteria_final"]
    specs = [("BBB_Martins", "BBB / B3DB", "공통 필수", "youden_j", "≥"),
             ("AMES", "AMES / 통합 자료", "공통 필수", "safety_focused", "<"),
             ("hERG", "hERG / ChEMBL", "Tier 1 추가", "safety_focused", "<"),
             ("DILI", "DILI / DILIst", "경고 전용", "default_0.5", "≥")]
    rows = []
    for ep, label, role, rule, op in specs:
        e = ext[ep]; n = e["sufficiency_check"]["actual"]
        metric = e["lockbox_metrics"]["by_threshold"][rule]
        cutoff = e["selected_thresholds"][rule]
        design = "Youden J" if ep == "BBB_Martins" else ("경고 기준" if ep == "DILI" else "보정 민감도≥85%")
        performance=percent(metric["sensitivity"]) + " / " + percent(metric["specificity"])
        rows.append([label, f"{n['calibration_total']:,} / {n['lockbox_total']:,}",
                      fixed(e["lockbox_metrics"]["roc_auc"], 3),
                      performance,
                     f"{op}{fixed(cutoff, 3)}; {role}", design])
    text3 = table("표 3. ADMET 외부 검증과 실제 선별 기준",
                  ["과제 / 외부 자료", "보정 / Lockbox n", "Lockbox AUC", "민감도 / 특이도", "적용 기준", "기준 선택"], rows,
                  "민감도·특이도는 각 행의 기준에 대응한다. DILI 행의 55.4%·55.0%는 기본 평가 임계값 0.500에서 얻었으며, 같은 값의 경고선을 후보 점검에 사용했다. 별도 안전성 중심 평가 임계값 0.118(표시값)에서는 83.3%·21.7%로, 0.500 경고선의 성능과 다르다. DILI 경고는 제외 기준이 아니다. 공통 필수는 BBB·AMES·구조 경고·용해도·중추신경계 물성의 5개 조건군(9조건)이다. 추가 공통 조건: PAINS=NIH=0, 예측 용해도≥−5.00, MW≤500.0, TPSA≤90.0, HBD≤3, logP≤5.00. Tier 1은 여기에 hERG 상한·BRENK=0·QED≥0.50·Caco-2≥−5.15 log10(cm/s)를 적용한다. ClinTox·장흡수·5항목 CNS MPO는 보조 지표다. 표시값은 반올림이며 실제 선별은 원정밀도와 비교 연산자를 유지한다.")
    master = read_tsv(repo / MASTER)
    rows6 = []
    for label, group in [("ChEMBL", [r for r in master if r["source_cohort"] == "ChEMBL37_VS"]),
                         ("REINVENT4", [r for r in master if r["source_cohort"] != "ChEMBL37_VS"]),
                         ("통합", master)]:
        def cell(rr):
            known = sum(bool(r["experimental_bace1_ic50_nm"]) for r in rr)
            return f"{len(rr)} ({len(rr)-known}/{known})"
        rows6.append([label, cell([r for r in group if r["final_tier"] == "Tier_C1_Core"]),
                      cell([r for r in group if r["final_tier"] == "Tier_C2_ClosedFlap_Expansion"]), cell(group)])
    text6 = table("표 6. 출처·Tier·BACE1 활성 기록에 따른 최종 후보 구성",
                  ["출처", "C1 전체 (미확인/확인)", "C2 전체 (미확인/확인)", "합계 (미확인/확인)"], rows6,
                  "미확인은 조사한 데이터베이스 범위 내에서 BACE1 실험 활성 기록이 확인되지 않았다는 뜻이다. Tier C1과 C2는 서로 겹치지 않는다.")
    idx=read_json(repo/'experiment/REPORT_DATA_INDEX.json')
    paths=idx['priority_2_stage_evidence']['funnel_summaries_json']
    gnn=read_json(repo/paths['stage2_bace_extval'])['scaffold_holdout']
    gnnrows=[]
    for key,label in [('gcn','GCN'),('gat','GAT'),('attentivefp','AttentiveFP')]:
        s=gnn['results'][key];m=s['lockbox_metrics_at_frozen_threshold']
        gnnrows.append([label,fixed(s['calibration_metrics']['roc_auc'],3),fixed(m['roc_auc'],3),
                        '≥'+fixed(s['calibration_youden_threshold_sigmoid_score'],3),
                        percent(m['balanced_accuracy']),percent(m['sensitivity']),percent(m['specificity']),fixed(m['mcc'],3)])
    m=gnn['consensus_2_of_3']['lockbox_metrics']
    gnnrows.append(['2-of-3 합의','—','—','각 기준의 2/3',percent(m['balanced_accuracy']),percent(m['sensitivity']),percent(m['specificity']),fixed(m['mcc'],3)])
    text2=table('표 2. GNN별 외부 검증과 동결 임계값의 Lockbox 성능',
                ['모델','보정 AUC','Lockbox AUC','점수 임계값','균형 정확도','민감도','특이도','MCC'],gnnrows,
                '보정 n=2,941, Lockbox n=2,939. 합의는 모델별 기준을 적용한 이진 투표이며 단일 연속 점수의 AUC·임계값과 구분한다. 표시 임계값은 반올림이며 실제 선별에는 원정밀도를 사용했다.')
    gate1=read_json(repo/paths['stage6_gate1_redocking']);follow=read_json(repo/paths['stage6_gate1_followup'])
    gate23=read_json(repo/paths['stage6_gate2_gate3'])
    four=read_json(repo/paths['stage8_chembl_4djv'])['step1_4djv_external_validation']
    runs={r['tag']:r for r in gate1['redocking_runs']};follow={r['tag']:r for r in follow}
    g1rows=[['Gate 1','4DJV / Asp93 양성자화','fresh 생성 입력','RMSD '+fixed(runs['4DJV_ASP93H_ASP289m_pH5_add4_default']['top1_by_CNNscore']['rmsd_A'],2)+' Å'],
            ['Gate 1','5HU1 / Asp93 양성자화','비교 조건 fresh·고리 2','RMSD '+fixed(follow['fresh_protfirst_5HU1_ASP93H_pucker2']['top1']['rmsd_A'],2)+' Å'],
            ['Gate 1','5HU1 / Asp289 양성자화','최종 주 조건·결정 고리 통제','RMSD '+fixed(follow['crystal_pucker_5HU1_ASP93m_ASP289H']['top1']['rmsd_A'],2)+' Å']]
    for prot,pdata in gate23['gate2_clinical'].items():
        drugs=pdata['drugs'];a=sum(min(d['ASP93_dist_A'],d['ASP289_dist_A'])<=3.5 for d in drugs);b=sum(max(d['ASP93_dist_A'],d['ASP289_dist_A'])<=3.5 for d in drugs)
        state='4DJV' if '4DJV' in prot else '5HU1'
        site='Asp289' if 'ASP289H' in prot else 'Asp93'
        g1rows.append(['Gate 2',f'{state} / {site} 양성자화',f'임상 억제제 {len(drugs)}종',f'Asp 하나 이상 {a}/{len(drugs)}, 둘 다 {b}/{len(drugs)}'])
    m5=gate23['gate3B_validation_lockbox']['5HU1_ASP289H_default']['metrics']['CNNaffinity'];m4=four['metric_roc_pr_auc']['CNNaffinity']['lockbox']
    for state,m in [('5HU1',m5),('4DJV',m4)]:
        g1rows.append(['Gate 3',state+' CNNaffinity','Selection / Lockbox 각 120종',f"Lockbox AUC {fixed(m['roc_auc'],3)}, ρ {fixed(m['spearman_pic50'],3)}"])
    purposes={'Gate 1':'결정 자세 재현','Gate 2':'임상 억제제 근접','Gate 3':'활성 구분·상관'}
    for row in g1rows:row[0]+=' · '+purposes[row[0]]
    text4=table('표 4. 도킹 검증의 입력 조건·목적과 결과',
                ['검증 단계','수용체·조건','평가 입력','주요 결과'],g1rows,
                'Gate 1은 결정 결합 자세의 재현, Gate 2는 임상 억제제의 촉매 잔기 근접, Gate 3은 활성·비활성 구분과 실측 활성값의 관련성을 평가한다. RMSD는 결정 자세와의 원자 위치 차이다. 최종 5HU1 조건의 fresh 입력에서 0.31 Å를 얻었다는 별도 기록은 확인되지 않았다. Gate 2는 거리 근접이며 실제 수소결합·활성을 입증하지 않는다. 구조와 양성자화 조건은 동시에 달라 플랩 하나의 인과 효과로 해석하지 않는다.')
    sp=idx['priority_1_ssot_remediation']['statistics_fdr_and_cluster']
    mol=read_tsv(repo/sp['stage_matched_effect_sizes_fdr']);sc=read_tsv(repo/sp['scaffold_cluster_sensitivity'])
    specs=[('OptionC_Total','max_2state_CNNaffinity','전체 / 최대 CNNaffinity'),
           ('OptionC_Total','docking_CNNaffinity','전체 / 5HU1 CNNaffinity'),
           ('OptionC_Total','LLE_CNN_5HU1','전체 / 5HU1 LLE'),
           ('OptionC_Total','QED','전체 / QED (보상)'),
           ('OptionC_Total','hERG','전체 / hERG 저해 (보상)'),
           ('Tier_C1_Core','max_2state_CNNaffinity','C1 / 최대 CNNaffinity')]
    ma,sb=[],[]
    for stage,metric,label in specs:
        r=next(r for r in mol if r['stage']==stage and r['metric']==metric)
        s=next(r for r in sc if r['stage']==stage and r['metric']==metric and r['cluster_agg']=='scaffold_median')
        ma.append([label,r['denovo_n']+'/'+r['chembl_n'],fixed(r['effect_size'],3),pq(r['p_value']),pq(r['q_fdr_global_69']),pq(r['q_fdr_within_stage_23'])])
        sb.append([label,s['n1']+'/'+s['n2'],fixed(s['cliffs_delta'],3),pq(s['p_value']),pq(s['q_fdr_within_11'])])
    text5a=table('표 5A. 분자 단위 효과크기와 BH 다중검정 보정',
                 ['범위 / 지표','n 생성/ChEMBL',"Cliff's δ",'원시 p','BH q69','BH q23'],ma,
                 'q69는 전체 69검정, q23은 각 비교군 내 23검정의 BH 보정값이다. 최대 CNNaffinity는 두 상태 중 최댓값이며 LLE는 5HU1 기반이다. 양의 효과크기는 생성군 값이 큰 방향이며 hERG 저해까지 안전성 우위를 뜻하지 않는다.')
    text5b=table('표 5B. 골격별 중앙값을 분석 단위로 한 민감도 분석',
                 ['범위 / 지표','n 골격 생성/ChEMBL',"Cliff's δ",'원시 p','BH q11'],sb,
                 '각 골격 내 중앙값을 대표값으로 사용하고 비교군별 11검정에 BH 보정을 적용했다. 분자 단위 분석과 다른 분석 단위이며 유의성 미확인은 효과 소멸·동등성 입증이 아니다.')
    return {"2":text2,"3":text3,"4":text4,"5A":text5a,"5B":text5b,"6":text6}, {
        "admet_external":ext,"applied_criteria":tier,"master":master,"gnn":gnn,
        "gate1":gate1,"gate1_followup":follow,"gate2_gate3":gate23,"gate3_4djv":four,
        "molecule_statistics":mol,"scaffold_statistics":sc}


def verify_expected_tables(tables, expected_texts):
    """All cells, exact order, duplicates and headers. The expected input is freshly built from SSOT."""
    def norm(s):
        return re.sub(r"[\s\u200b*`]+", "", s)
    errors = []
    for key, expected in expected_texts.items():
        # Parser kept local to avoid importing the whole validator.
        lines = [l for l in expected.splitlines() if l.startswith("|")]
        hdr = [c.strip() for c in lines[0].strip("|").split("|")]
        body = [[c.strip() for c in l.strip("|").split("|")] for l in lines[2:]]
        found = [(h, rs) for h, rs in tables if list(map(norm, h)) == list(map(norm, hdr))]
        if len(found) != 1:
            errors.append(f"Table{key}: expected exactly one panel with headers {hdr}; found {len(found)}")
        elif [[norm(c) for c in r] for r in found[0][1]] != [[norm(c) for c in r] for r in body]:
            errors.append(f"Table{key}: cell/ID/order/row-count mismatch against source-derived contract")
    return errors


def numeric_citations(md_text, catalog=None):
    m = re.search(r"^#{2,4}\s*[\d.]*\s*(?:참고문헌|References)\b", md_text, re.M | re.I)
    if not m:
        return {"pass": False, "errors": ["Bibliography section not found"]}
    body, refs = md_text[:m.start()], md_text[m.end():]
    entries = list(re.finditer(r"^\s*(?:\[(\d+)\]|(\d+)\.)\s+(.+?)(?=^\s*(?:\[\d+\]|\d+\.)\s+|\Z)", refs, re.M | re.S))
    errors, nums, ids = [], [], []
    # DOI parentheses are valid (Lipinski/Lancet): do not truncate identifiers at ')'.
    idpat = re.compile(r"10\.\d{4,9}/[^\s`<>]+|(?:arXiv:\s*)?\b\d{4}\.\d{4,5}\b", re.I)
    allowed = {p.get("doi", p.get("arxiv", "")).lower(): p for p in (catalog or [])}
    for e in entries:
        num, text = int(e.group(1) or e.group(2)), e.group(3)
        nums.append(num)
        identifiers = [re.sub(r'^arxiv:\s*','',x.rstrip(".,;*").lower()) for x in idpat.findall(text)]
        if len(set(identifiers)) != 1:
            errors.append(f"Reference[{num}]: expected exactly one paper identifier")
            continue
        ident = identifiers[0]; ids.append(ident)
        if allowed and ident not in allowed:
            errors.append(f"Reference[{num}]: unverified identifier {ident}")
        elif allowed:
            title = re.sub(r"[^\w]+", "", allowed[ident]["title"].casefold())
            content = re.sub(r"[^\w]+", "", text.casefold())
            if title not in content:
                errors.append(f"Reference[{num}]: title differs from verified metadata")
            paper=allowed[ident]
            author=re.sub(r'[^\w]+','',paper['authors'][0].casefold())
            if author not in content:
                errors.append(f"Reference[{num}]: representative author missing/different")
            if not re.search(rf"\b{paper['year']}\b",text):
                errors.append(f"Reference[{num}]: publication year missing/different")
            venue=paper.get('journal') or paper.get('venue')
            if not venue or re.sub(r'[^\w]+','',venue.casefold()) not in content:
                errors.append(f"Reference[{num}]: journal/venue missing/different")
    if nums != list(range(1, len(nums)+1)):
        errors.append("Bibliography numbering is not unique/contiguous/in order")
    if len(ids) != len(set(ids)):
        errors.append("Duplicate bibliography paper identifier")
    if allowed and not set(allowed) <= set(ids):
        errors.append("Existing verified paper(s) missing from bibliography")
    seen, cited = [], set()
    for c in re.finditer(r"(?<!!)\[(\d+(?:\s*(?:,|[-–])\s*\d+)*)\](?!\()", body):
        values = []
        for part in c.group(1).split(","):
            bounds = re.split(r"[-–]", part.strip())
            if len(bounds) == 2:
                lo, hi = map(int, bounds)
                if not 1 <= lo <= hi <= len(entries):
                    errors.append("Invalid citation range"); continue
                values.extend(range(lo, hi+1))
            else:
                values.append(int(bounds[0]))
        for n in values:
            if n not in cited: seen.append(n)
            cited.add(n)
    if cited - set(nums): errors.append(f"Unregistered citation(s): {sorted(cited-set(nums))}")
    if set(nums) - cited: errors.append(f"Uncited paper(s): {sorted(set(nums)-cited)}")
    if seen != list(range(1,len(nums)+1)): errors.append("Citations are not numbered in first-appearance order")
    return {"pass": not errors, "format": "numeric", "bibliography_papers_count": len(ids), "errors": errors}


def reference_entry(paper):
    """Compact display; complete indexed author arrays remain in provenance JSON."""
    authors=paper['authors'][0]+(' et al.' if len(paper['authors'])>1 else '')
    venue=paper.get('journal') or paper['venue']
    detail=''
    if paper.get('volume'):
        detail=' '+paper['volume']
        if paper.get('issue'):detail+='('+paper['issue']+')'
        if paper.get('pages'):detail+=':'+paper['pages']
    ident='https://doi.org/'+paper['doi'] if paper.get('doi') else 'arXiv: '+paper['arxiv']
    return f"{authors} ({paper['year']}). {paper['title']}. {venue}{detail}. {ident}"
