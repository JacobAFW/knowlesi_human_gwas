#!/usr/bin/env python3
"""
build_subpheno.py  —  Severity sub-phenotype metadata merge for the P. knowlesi human GWAS.

GOAL: one row per GENOTYPED GWAS sample (anchor = largest local set, host_leads_regions.fam,
n=2156), carrying:
  - severity (Sm/Um) taken from EXISTING severity fields (NEVER recomputed), coalesced across
    sources in a fixed priority, with the source recorded;
  - each WHO severe-malaria component as a Y/N/NA flag, taken from the EXISTING precomputed flag
    in whichever source has it (priority PACKNOW > data_sws > Hans); only where NO source carries a
    flag do we derive from the continuous lab using documented WHO thresholds, TAGGED as derived;
  - the continuous surrogate labs (for the hb/creatinine warpedLMM track and transparency);
  - full per-field provenance.

Identifiers: anchor IID -> studycode token; join clinical masters by code; join Matt's statewide
surveillance (data_sws) by IC number (the only bridge). IC is a government ID: used ONLY as an
in-memory join key and NEVER written to the output.

Sources (all under /mnt/user-data/uploads):
  anchor      Human_GWAS/phewas/host_leads_regions.fam
  gwas_ext    Human_GWAS/Figures/Figure_1_&_ass_analyses/map/gwas_metadata_extended.tsv  (GWAS sevemal, demo)
  gwas_hba    Human_GWAS/Figures/1000g/gwas_metadata_hba.tsv                             (hba genotypes, sevemal)
  sabah       inputs/Sabah_MASTER_patientsummary_30.4.26.xlsx   (code, cccode, icnum, sevmal_stata, labs, gcs)
  data_sws    inputs/data_sws.rds                               (IC-keyed; precomputed WHO flags + labs)
  packnow     full_datasets/Copy_of_PACKNOW_baseline.xlsx       (code, per-criterion sevmal* flags, labs, gcs)
  hans        Human_GWAS/Figures/1000g/Alpha_globin_metadata_for_Hans_23.3.23.xlsx (code, flags, labs)
  full        full_datasets/full_dataset_011223.csv             (studycode, harmonised labs)
  acc         full_datasets/A_CC_master_19.6.16.xlsx            (code, studyid, icnum/iccard  -> IC source)
  sms         inputs/SMS_Single_Mastersheet-06-02-2022.xlsx     (studycode, nt_ic             -> IC source)
"""
import re, csv, json
from collections import defaultdict, Counter
import openpyxl, pyreadr

U = "/mnt/user-data/uploads"
OUT = "/tmp/subpheno"

# ---------- normalisers ----------
def ncode(s):
    if s is None: return None
    s = re.sub(r'[^A-Z0-9]', '', str(s).strip().upper())
    return s or None
def nIC(s):
    if s is None: return None
    d = re.sub(r'[^0-9]', '', str(s))
    return d if len(d) >= 6 else None
def token(cel):
    m = re.search(r'_([A-Za-z0-9]+)\.CEL$', str(cel))
    return ncode(m.group(1)) if m else ncode(cel)

def sev_norm(v):
    """Map any existing severity value to Sm / Um / Um_likely / None. Never invents severity."""
    if v is None: return None
    s = str(v).strip().lower()
    if s in ('', 'nan', 'na', 'none'): return None
    if s.startswith('likely um'): return 'Um_likely'
    if s in ('sm', '1', '1.0', 'yes', 'severe', 'true'): return 'Sm'
    if s in ('um', '0', '0.0', 'no', 'uncomplicated', 'false'): return 'Um'
    if s in ('control',): return 'Control'
    return None
def flag_norm(v):
    if v is None: return None
    s = str(v).strip().lower()
    if s in ('yes', '1', '1.0', 'y', 'true', 'severe'): return 'Y'
    if s in ('no', '0', '0.0', 'n', 'false'): return 'N'
    return None
def numv(v):
    if v is None: return None
    try:
        f = float(str(v).strip())
        return f
    except: return None

def xlsx_rows(path, sheet=None, cols=None):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb[sheet] if sheet else wb.active
    it = ws.iter_rows(values_only=True)
    hdr = [str(c) if c is not None else '' for c in next(it)]
    idx = {c: i for i, c in enumerate(hdr)}
    keep = cols if cols else hdr
    keep = [c for c in keep if c in idx]
    for row in it:
        yield {c: row[idx[c]] for c in keep}
    wb.close()

# ---------- 1. anchor ----------
anchor = []
with open(f"{U}/Human_GWAS/phewas/host_leads_regions.fam") as f:
    for line in f:
        iid = line.split()[0]
        anchor.append({'iid': iid, 'sample': token(iid)})
print("anchor samples:", len(anchor))

# ---------- 2. code -> IC map (Sabah icnum + A_CC icnum/iccard direct & via cccode + SMS nt_ic) ----------
code2ic = defaultdict(set); code2ccc = {}
for r in xlsx_rows(f"{U}/inputs/Sabah_MASTER_patientsummary_30.4.26.xlsx", cols=['code','icnum','cccode']):
    c = ncode(r.get('code'))
    if not c: continue
    if nIC(r.get('icnum')): code2ic[c].add(nIC(r['icnum']))
    if ncode(r.get('cccode')): code2ccc[c] = ncode(r['cccode'])
ccc2ic = defaultdict(set); acc_code_ic = defaultdict(set)
for r in xlsx_rows(f"{U}/full_datasets/A_CC_master_19.6.16.xlsx", sheet='Data', cols=['code','studyid','icnum','iccard']):
    ic = nIC(r.get('icnum')) or nIC(r.get('iccard'))
    if not ic: continue
    if ncode(r.get('code')): acc_code_ic[ncode(r['code'])].add(ic)
    if ncode(r.get('studyid')): ccc2ic[ncode(r['studyid'])].add(ic)
# SMS studycode -> nt_ic (scan every sheet with studycode + an IC col)
wb = openpyxl.load_workbook(f"{U}/inputs/SMS_Single_Mastersheet-06-02-2022.xlsx", read_only=True, data_only=True)
for sh in wb.sheetnames:
    ws = wb[sh]
    try: h = [str(c).lower() if c is not None else '' for c in next(ws.iter_rows(min_row=1, max_row=1, values_only=True))]
    except StopIteration: continue
    cc = next((i for i,x in enumerate(h) if x in ('studycode','study code')), None)
    ic = next((i for i,x in enumerate(h) if x in ('nt_ic','ic','icnum')), None)
    if cc is None or ic is None: continue
    for row in ws.iter_rows(min_row=2, values_only=True):
        if cc < len(row) and ic < len(row):
            c = ncode(row[cc]); v = nIC(row[ic])
            if c and v: code2ic[c].add(v)
wb.close()
# fold in A_CC direct + via cccode
for c in list(code2ic) + list(anchor and [a['sample'] for a in anchor]):
    pass
def ic_for(code):
    s = set(code2ic.get(code, set())) | set(acc_code_ic.get(code, set()))
    if code in code2ccc: s |= ccc2ic.get(code2ccc[code], set())
    return s
print("codes with >=1 IC:", sum(1 for c in set(list(code2ic)+list(acc_code_ic)) if ic_for(c)))

# ---------- 3. load sources keyed by code ----------
def load_by_code(path, code_col, cols, sheet=None):
    d = {}
    for r in xlsx_rows(path, sheet=sheet, cols=[code_col]+cols):
        c = ncode(r.get(code_col))
        if c and c not in d: d[c] = r
    return d

# v3: pull rr (resp rate), hco3/hco3_combined (bicarbonate), glu (glucose) from the Sabah master —
# v2 never loaded these three, which is why resp_distress derivation was impossible (had SpO2 via sao2
# but no RR) and acidosis/hypoglycaemia derivation was starved for the large Sabah-covered Um set.
SAB_LABS = ['hb','plat','creat','tbil','gcs','sbp','dbp','sao2','pco2','po2','so2','tco2','totalhba',
            'rr','hco3','hco3_combined','glu']
# v2: the primary Sabah master ALSO carries the precomputed WHO component flags — v1 never used them.
# NOTE: in the Sabah master 'anaemia' is GENERAL anaemia (~33% +ve, median Hb 11.3) — NOT the WHO severe
# criterion. The severe-anaemia flag is 'anaemia_sevmal' (rare, Hb<7). We load anaemia_sevmal and use it
# for the anaemia component. The other Sabah flags (arf/jaund/... rare +ve) ARE the WHO severe-criterion
# flags, matching the identically-named columns in data_sws and Hans.
SAB_FLAGS = ['anaemia_sevmal','arf','jaund','rdsmal','shock','acid','hyperpar','hypogly','bleedmal','lactmal','convul']
sabah = load_by_code(f"{U}/inputs/Sabah_MASTER_patientsummary_30.4.26.xlsx", 'code',
                     ['sevmal_stata','sevmal_baseline','sevmal_total','cccode']+SAB_LABS+SAB_FLAGS)
# v2: older Sabah master (22.2.23) as a low-priority fallback for codes dropped from the 30.4.26 master.
SABOLD_LABS = ['hb','plat','creat','tbil','gcs','sbp','dbp','sao2','pco2','po2','so2','tco2','hco3','dbil',
               'rr','hco3_combined','glu']  # v3: same rr/hco3_combined/glu additions in the old master
sabold = load_by_code(f"{U}/full_datasets/Sabah_MASTER_patientsummary_22.2.23.xlsx", 'code',
                      ['sevmal_stata','sevmal_total','cccode']+SABOLD_LABS+SAB_FLAGS, sheet='Data')
# v2: newer QECK/QEC/QECF controls — continuous labs only (controls carry no severe-criteria flags).
QECK_LABS = ['hb','plat','plt','crea2','creatinine','bilirubin_total','lactate','glucose','gcs','sbp','dbp','rr',
             'sao2phy','parasite_count_wbc','parasite_count_rbc']
qeck = load_by_code(f"{U}/full_datasets/QECK_QEC_QECF_controls_combined_19.6.24.xlsx", 'code', QECK_LABS, sheet='Sheet1')
# v3: PACKNOW also carries 4 precomputed flags v2 ignored: sevmalbp (shock), sevmalbld (bleeding),
# sevmalgcs (coma via GCS criterion), sevmalconv (convulsions). Wired into the components below.
PACK_FLAGS = ['sevmalhb','sevmalcr','sevmalglu','sevmallac','sevmalbic','sevmalpar','sevmalbil',
              'sevmalbp','sevmalbld','sevmalgcs','sevmalconv']
PACK_LABS  = ['hb','plat','creat','tbil','gluc','gcs','sbp','dbp','o2','resp','pco2','po2','so2','tco2']
packnow = load_by_code(f"{U}/full_datasets/Copy_of_PACKNOW_baseline.xlsx", 'code',
                       ['sevmal']+PACK_FLAGS+PACK_LABS, sheet='Sheet1')
HANS_FLAGS = ['anaemia','arf','rdsmal','shock','acid','bleedmal','jaund','hyperpar','hypogly','convul','lactmal',
              'sevmal_multiple','sevmal_hyperpar_only']
HANS_LABS  = ['hb','hct','mcv','lac','hco3','angap','gluc','creatinine','plat','pcfinal']
hans = load_by_code(f"{U}/Human_GWAS/Figures/1000g/Alpha_globin_metadata_for_Hans_23.3.23.xlsx", 'code',
                    ['sevmal']+HANS_FLAGS+HANS_LABS, sheet='Data')
full = {}
for r in csv.DictReader(open(f"{U}/full_datasets/full_dataset_011223.csv")):
    c = ncode(r.get('studycode'))
    if c and c not in full: full[c] = r
# GWAS metadata (authoritative severity + demographics)
gext = {}
for r in csv.DictReader(open(f"{U}/Human_GWAS/Figures/Figure_1_&_ass_analyses/map/gwas_metadata_extended.tsv"), delimiter='\t'):
    gext[ncode(r['Sample'])] = r
ghba = {}
for r in csv.DictReader(open(f"{U}/Human_GWAS/Figures/1000g/gwas_metadata_hba.tsv"), delimiter='\t'):
    ghba[ncode(r['Sample'])] = r

# data_sws keyed by IC
sws_df = list(pyreadr.read_r(f"{U}/inputs/data_sws.rds").values())[0]
SWS_FLAGS = ['jaund','arf','rdsmal','shock','acid','anaemia','hyperpar','hypogly','coma','conv','bleedmal']
SWS_LABS  = ['hb','haemo','plt','crea','creatin','bil','tbil','lact','lactate','bicarb','bcarbonat','glucose','bsl',
             'rr','o2sats','bpsyst','gcs','pcfinal','prstaemia']
sws_by_ic = {}
cols_have = [c for c in ['icnum','sevemal','severemal','sevmal_final']+SWS_FLAGS+SWS_LABS if c in sws_df.columns]
for rec in sws_df[cols_have].to_dict('records'):
    ic = nIC(rec.get('icnum'))
    if ic and ic not in sws_by_ic: sws_by_ic[ic] = rec
def sws_for(code):
    for ic in ic_for(code):
        if ic in sws_by_ic: return sws_by_ic[ic]
    return None

# ---------- 4. component & continuous config ----------
# component -> {source: column}. Priority order of sources applied below.
# v2 FIX: v1 keyed data_sws entries as 'data_sws' but the per-sample record dict was built with key
# 'sws', so rec.get('data_sws') was ALWAYS None and Matt's precomputed surveillance flags were silently
# dropped (falling through to hans/derived). Keys are now unified to the record keys actually present:
# packnow, sabah (primary master, previously unused for flags), sws (data_sws), hans, sabold (old master).
# 'sws' has no lactate flag column.
# v3 CHANGES vs v2:
#  - shock now also reads PACKNOW 'sevmalbp'; bleeding reads PACKNOW 'sevmalbld' (v2 left these unused).
#  - The v2 'cerebral' component conflated two distinct WHO criteria (coma/impaired-consciousness and
#    multiple convulsions). v3 SPLITS it into faithful, separately-scanable components:
#       'coma'        : impaired consciousness — sws 'coma', PACKNOW 'sevmalgcs'; derive GCS<11.
#       'convulsions' : multiple convulsions   — sabah 'convul', hans 'convul', sabold 'convul',
#                       PACKNOW 'sevmalconv', sws 'conv' (empty in data_sws but harmless). No lab
#                       derivation exists for convulsions, so it stays precomputed-or-NA (honest).
#    A convenience union 'cerebral_any' (Y if either coma or convulsions is Y; N if both N; else NA) is
#    still emitted for backward comparability with v2, tagged as a union (never a primary criterion).
COMPONENTS = {
 'anaemia':       {'packnow':'sevmalhb', 'sabah':'anaemia_sevmal', 'sws':'anaemia', 'hans':'anaemia'},
 'aki_renal':     {'packnow':'sevmalcr', 'sabah':'arf',     'sws':'arf',     'hans':'arf',     'sabold':'arf'},
 'jaundice':      {'packnow':'sevmalbil','sabah':'jaund',   'sws':'jaund',   'hans':'jaund',   'sabold':'jaund'},
 'resp_distress': {                      'sabah':'rdsmal',  'sws':'rdsmal',  'hans':'rdsmal',  'sabold':'rdsmal'},
 'shock':         {'packnow':'sevmalbp', 'sabah':'shock',   'sws':'shock',   'hans':'shock',   'sabold':'shock'},
 'acidosis':      {'packnow':'sevmalbic','sabah':'acid',    'sws':'acid',    'hans':'acid',    'sabold':'acid'},
 'hyperparasit':  {'packnow':'sevmalpar','sabah':'hyperpar','sws':'hyperpar','hans':'hyperpar','sabold':'hyperpar'},
 'hypoglycaemia': {'packnow':'sevmalglu','sabah':'hypogly', 'sws':'hypogly', 'hans':'hypogly', 'sabold':'hypogly'},
 'coma':          {'packnow':'sevmalgcs','sws':'coma'},
 'convulsions':   {'packnow':'sevmalconv','sabah':'convul','sws':'conv','hans':'convul','sabold':'convul'},
 'bleeding':      {'packnow':'sevmalbld','sabah':'bleedmal','sws':'bleedmal','hans':'bleedmal','sabold':'bleedmal'},
 'lactate':       {'packnow':'sevmallac','sabah':'lactmal',                  'hans':'lactmal', 'sabold':'lactmal'},
}
SRC_PRIORITY = ['packnow','sabah','sws','hans','sabold']

# continuous surrogate -> {source: column}. Priority: study masters first, then derived sources.
def g(rec, col):
    return rec.get(col) if rec else None
CONT = {  # canonical -> list of (source, column) in priority order; v2 adds sabold/qeck fallbacks
 'hb':          [('sabah','hb'),('packnow','hb'),('hans','hb'),('sws','haemo'),('sws','hb'),('full','Hb'),('sabold','hb'),('qeck','hb')],
 'creatinine':  [('sabah','creat'),('packnow','creat'),('hans','creatinine'),('sws','creatin'),('sws','crea'),('full','creatinine'),('sabold','creat'),('qeck','creatinine'),('qeck','crea2')],
 'bilirubin':   [('sabah','tbil'),('packnow','tbil'),('sws','tbil'),('sws','bil'),('full','bilirubin'),('sabold','tbil'),('qeck','bilirubin_total')],
 'platelets':   [('sabah','plat'),('packnow','plat'),('hans','plat'),('sws','plt'),('full','platelets'),('sabold','plat'),('qeck','plat'),('qeck','plt')],
 # v3: add Sabah master glu/hco3/rr (large Um coverage) so acidosis/hypoglycaemia/resp_distress can derive
 'glucose':     [('sabah','glu'),('packnow','gluc'),('hans','gluc'),('sws','glucose'),('sws','bsl'),('full','glucose'),('sabold','glu'),('qeck','glucose')],
 'bicarbonate': [('sabah','hco3_combined'),('sabah','hco3'),('hans','hco3'),('sws','bicarb'),('sws','bcarbonat'),('full','bicarbonate'),('sabold','hco3_combined'),('sabold','hco3')],
 'lactate_val': [('hans','lac'),('sws','lact'),('sws','lactate'),('qeck','lactate')],
 'parasitemia': [('full','parasitemia'),('hans','pcfinal'),('sws','pcfinal'),('sws','prstaemia'),('qeck','parasite_count_wbc')],
 'oxygen_sat':  [('sws','o2sats'),('full','oxygen_saturation'),('packnow','o2'),('sabah','sao2'),('sabold','sao2'),('qeck','sao2phy')],
 # v3: Sabah/old-Sabah rr added first (1249 anchor codes); PACKNOW 'resp' is categorical Normal/Abnormal
 # (non-numeric) so it is dropped from the numeric resp_rate chain.
 'resp_rate':   [('sabah','rr'),('sabold','rr'),('sws','rr'),('full','respiratory_rate'),('qeck','rr')],
 'systolic_bp': [('sabah','sbp'),('packnow','sbp'),('sws','bpsyst'),('full','systolic_BP'),('sabold','sbp'),('qeck','sbp')],
 'gcs':         [('sabah','gcs'),('packnow','gcs'),('sws','gcs'),('sabold','gcs'),('qeck','gcs')],
}
# WHO derivation thresholds (used ONLY where no precomputed flag exists; result tagged 'derived')
def derive(comp, C):
    hb=C['hb']; cr=C['creatinine']; bil=C['bilirubin']; bic=C['bicarbonate']; glu=C['glucose']
    par=C['parasitemia']; o2=C['oxygen_sat']; rr=C['resp_rate']; sbp=C['systolic_bp']; gcs=C['gcs']; lac=C['lactate_val']
    if comp=='anaemia' and hb is not None: return 'Y' if hb<7 else 'N'
    if comp=='aki_renal' and cr is not None: return 'Y' if cr>265 else 'N'
    if comp=='jaundice' and bil is not None:
        if bil>50 and ((par is not None and par>20000) or (cr is not None and cr>132)): return 'Y'
        return 'N' if (par is not None or cr is not None) else None
    if comp=='acidosis' and bic is not None: return 'Y' if bic<15 else 'N'
    if comp=='hyperparasit' and par is not None: return 'Y' if par>100000 else 'N'
    if comp=='hypoglycaemia' and glu is not None: return 'Y' if glu<2.2 else 'N'
    if comp=='shock' and sbp is not None: return 'Y' if sbp<80 else 'N'
    if comp=='resp_distress' and o2 is not None and rr is not None: return 'Y' if (o2<92 and rr>30) else 'N'
    if comp=='coma' and gcs is not None: return 'Y' if gcs<11 else 'N'  # v3: coma derives from GCS<11
    # 'convulsions' has NO lab surrogate — never derived (stays precomputed-or-NA; honest).
    if comp=='lactate' and lac is not None: return 'Y' if lac>4 else 'N'
    return None

# ---------- 5. assemble ----------
rows = []; prov = Counter()
for a in anchor:
    code = a['sample']
    S = {'GWAS_Sample': code, 'array_iid': a['iid']}
    rec = {'sabah':sabah.get(code),'packnow':packnow.get(code),'hans':hans.get(code),
           'full':full.get(code),'gext':gext.get(code),'ghba':ghba.get(code),'sws':sws_for(code),
           'sabold':sabold.get(code),'qeck':qeck.get(code)}
    # -- severity (existing values only; GWAS authoritative, then coalesce) --
    sev=None; sev_src=None; sev_raw=None
    order = [('gwas_extended', g(rec['gext'],'sevemal')),
             ('gwas_hba',      g(rec['ghba'],'sevemal')),
             ('sabah_sevmal_stata', g(rec['sabah'],'sevmal_stata')),
             ('data_sws_severemal', g(rec['sws'],'severemal') if rec['sws'] else None),
             ('packnow_sevmal', g(rec['packnow'],'sevmal')),
             ('full_dataset',   g(rec['full'],'sevemal'))]
    for src,val in order:
        n = sev_norm(val)
        if n is not None:
            sev, sev_src, sev_raw = n, src, val; break
    S['severity'] = sev or 'NA'
    S['severity_source'] = sev_src or 'none'
    S['severity_raw'] = '' if sev_raw is None else str(sev_raw)
    S['in_gwas_case_metadata'] = 'Y' if (code in gext or code in ghba) else 'N'
    # -- continuous surrogates (coalesce best non-missing by priority) --
    C = {}
    for canon, chain in CONT.items():
        val=None; src=None
        for s,col in chain:
            v = numv(g(rec.get(s), col))
            if v is not None: val,src=v,s; break
        C[canon]=val
        S[canon]='' if val is None else val
        S[canon+'_src']=src or ''
    # -- WHO component flags (precomputed by priority; else derive; tagged) --
    for comp, srcmap in COMPONENTS.items():
        flag=None; fsrc=None
        for s in SRC_PRIORITY:
            if s in srcmap and rec.get(s):
                fv = flag_norm(g(rec[s], srcmap[s]))
                if fv is not None: flag,fsrc=fv,s; break
        if flag is None:
            dv = derive(comp, C)
            if dv is not None: flag,fsrc=dv,'derived'
        S[comp]=flag or 'NA'
        S[comp+'_src']=fsrc or 'none'
        prov[(comp,fsrc or 'none')]+=1
    # -- v3: cerebral_any = union of coma & convulsions (documented convenience; not a primary criterion) --
    cm, cv = S['coma'], S['convulsions']
    if cm=='Y' or cv=='Y':      S['cerebral_any']='Y'
    elif cm=='N' and cv=='N':   S['cerebral_any']='N'
    elif 'N' in (cm,cv):        S['cerebral_any']='N_partial'  # one N, other NA -> no positive, but incomplete
    else:                       S['cerebral_any']='NA'
    S['cerebral_any_src']='union(coma,convulsions)'
    # multiple-criteria context (existing, not recomputed)
    S['sevmal_multiple_hans'] = '' if not rec['hans'] else (g(rec['hans'],'sevmal_multiple') or '')
    S['hba37']= g(rec['ghba'],'hba37') if rec['ghba'] else ''
    rows.append(S)

# ---------- 6. write ----------
import os; os.makedirs(OUT, exist_ok=True)
cols = (['GWAS_Sample','array_iid','severity','severity_source','severity_raw','in_gwas_case_metadata']
        + [c for canon in CONT for c in (canon, canon+'_src')]
        + [c for comp in COMPONENTS for c in (comp, comp+'_src')]
        + ['cerebral_any','cerebral_any_src','sevmal_multiple_hans','hba37'])
OUTTSV=f"{OUT}/gwas_severity_subphenotypes_v3.tsv"
with open(OUTTSV,"w",newline='') as f:
    w=csv.DictWriter(f, fieldnames=cols, delimiter='\t'); w.writeheader()
    for r in rows: w.writerow(r)
print("wrote", OUTTSV, "rows:", len(rows))
# privacy assertion: no IC/name/DOB columns; assert no long govt-ID-like token leaks into flag/severity cols
import re as _re
for r in rows:
    for k,v in r.items():
        if k=='array_iid': continue  # genotyping barcode, not a government ID
        if isinstance(v,str) and _re.search(r'\d{9,}', v):
            raise SystemExit(f"PRIVACY FAIL: long-digit value in {k}: {v}")
print("privacy check passed (no IC-like tokens outside array_iid)")

# ---------- QC ----------
sevc = Counter(r['severity'] for r in rows)
print("severity:", dict(sevc))
smum = [r for r in rows if r['severity'] in ('Sm','Um')]
sm = [r for r in rows if r['severity']=='Sm']
print("Sm:", len(sm), " Um:", sum(1 for r in rows if r['severity']=='Um'), " Um_likely:",
      sum(1 for r in rows if r['severity']=='Um_likely'))
print("\ncomponent flag completeness among Sm (n=%d): Y / N / NA  [src breakdown]"%len(sm))
qc={}
for comp in COMPONENTS:
    yy=sum(1 for r in sm if r[comp]=='Y'); nn=sum(1 for r in sm if r[comp]=='N'); na=sum(1 for r in sm if r[comp]=='NA')
    srcs=Counter(r[comp+'_src'] for r in sm if r[comp] in ('Y','N'))
    qc[comp]={'Y':yy,'N':nn,'NA':na,'src':dict(srcs)}
    print(f"  {comp:<15} Y={yy:<4} N={nn:<4} NA={na:<4}  {dict(srcs)}")
# reduction in derived reliance (all Sm+Um), and precomputed vs derived tallies
smum=[r for r in rows if r['severity'] in ('Sm','Um')]
red={}
for comp in COMPONENTS:
    c=Counter(r[comp+'_src'] for r in smum)
    red[comp]={'precomputed':sum(v for k,v in c.items() if k not in ('derived','none')),
               'derived':c.get('derived',0),'none':c.get('none',0)}
print("\nSm+Um flag provenance (precomputed / derived / none):")
for comp,d in red.items(): print(f"  {comp:<15} precomp={d['precomputed']:<5} derived={d['derived']:<5} none={d['none']:<5}")
json.dump({'severity':dict(sevc),'components_among_Sm':qc,
           'reduction_smum':red,
           'flag_provenance_all':{f"{k[0]}:{k[1]}":v for k,v in prov.items()}},
          open(f"{OUT}/qc_report_v3.json","w"), indent=2)
print("\nQC written to qc_report_v3.json")
