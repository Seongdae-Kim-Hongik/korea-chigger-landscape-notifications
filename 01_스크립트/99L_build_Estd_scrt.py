#!/usr/bin/env python3
# Part of the public analysis code for scrub typhus notifications in Korean districts, 2011-2025 (MIT licence). Inputs are read from environment variables; see README.md.
import os, sqlite3, unicodedata
import numpy as np, pandas as pd
NFC = lambda s: unicodedata.normalize("NFC", str(s))
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); PAN = os.path.join(ROOT, "02_패널")
HW = os.environ["ST_PROJECT"]; SEL = os.path.join(ROOT, "04_분석", "SCRT", "gate", "E"); os.makedirs(SEL, exist_ok=True)
DB = os.environ["ST_REF_DATASET"]; SRC = os.path.join(HW, "01_데이터", "age_final.parquet"); KD = os.path.join(HW, "01_데이터", "KOSIS_인구2025")
Y0, Y1 = 2011, 2025
con = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
base = pd.read_sql("select year, key, fbd_region, sigungu_cd, population from disease_panel where tag='PERIO'", con)
base["fbd_region"] = base.fbd_region.map(NFC); base["key"] = base.key.map(NFC); base["sigungu_cd"] = base.sigungu_cd.astype(str).str.replace(r"\.0$", "", regex=True)
assert len(base) == 3206 and base.sigungu_cd.nunique() == 229
ry = pd.read_sql("select year, key, fbd_region, population from region_year where year=2025", con); ry["fbd_region"] = ry.fbd_region.map(NFC); ry["key"] = ry.key.map(NFC)
cd = base.drop_duplicates("fbd_region").set_index("fbd_region").sigungu_cd
assert set(ry.fbd_region) == set(cd.index) and len(ry) == 229 and ry.population.gt(0).all()
ry["sigungu_cd"] = ry.fbd_region.map(cd); base = pd.concat([base, ry[base.columns]], ignore_index=True)
A = pd.read_parquet(SRC); A = A[A.year.between(Y0, Y1)].copy(); A["sigungu_cd"] = A.sigungu_cd.astype(str)
assert set(A.sigungu_cd) == set(base.sigungu_cd), set(A.sigungu_cd) ^ set(base.sigungu_cd)
AG = ["0~9세", "10~19세", "20~29세", "30~39세", "40~49세", "50~59세", "60~69세", "70세 이상"]
P = A[(A.disease == "수두") & (A.age != "연령미상") & (A.year <= 2024)].groupby(["year", "sigungu_cd", "sex", "age"], as_index=False).population.first()
assert len(P) == 229 * 14 * 16, len(P)
def kosis(ym):
    K = pd.read_csv(os.path.join(KD, f"DT_1B04005N_{ym}.csv"), dtype=str, encoding="utf-8-sig"); K = K[(K.C1.str.len() == 5) & (K.C2 != "0")].copy()
    lo = K.C2_NM.str.extract(r"^(\d+)")[0].astype(int); K["age"] = [AG[min(v // 10, 7)] for v in lo]; K["sex"] = K.ITM_ID.map({"T3": "남", "T4": "여"})
    K = K[K.sex.notna()]; K["v"] = pd.to_numeric(K.DT); return K.groupby(["C1", "C1_NM", "sex", "age"], as_index=False).v.sum()
K24, K25 = kosis("202412"), kosis("202512")
a24 = P[P.year == 2024].pivot_table(index="sigungu_cd", columns=["sex", "age"], values="population")
k24 = K24.pivot_table(index=["C1", "C1_NM"], columns=["sex", "age"], values="v")[a24.columns]
sig_k = {tuple(r): ix for ix, r in zip(k24.index, k24.values.astype(int))}
cw = {}
for sc, r in zip(a24.index, a24.values.astype(int)):
    hit = sig_k.get(tuple(r)); assert hit is not None, f"값 일치 없음 {sc}"; cw[sc] = hit
CW = pd.DataFrame([(s, c, n) for s, (c, n) in cw.items()], columns=["sigungu_cd", "kosis_C1", "kosis_C1_NM"])
assert CW.sigungu_cd.nunique() == 229 and CW.kosis_C1.nunique() == 229
CW.to_csv(os.path.join(SEL, "E_kosis대응_2025_SCRT.csv"), index=False, encoding="utf-8-sig")
P25 = K25.merge(CW, left_on=["C1", "C1_NM"], right_on=["kosis_C1", "kosis_C1_NM"])[["sigungu_cd", "sex", "age", "v"]].rename(columns={"v": "population"}); P25["year"] = 2025
assert P25.sigungu_cd.nunique() == 229 and len(P25) == 229 * 16
P = pd.concat([P, P25[P.columns]], ignore_index=True)
tot = P.groupby(["year", "sigungu_cd"]).population.sum().rename("kp")
chk = base.set_index(["year", "sigungu_cd"]).join(tot); r = chk.population / chk.kp
print("[99L SCRT] 기준 총인구/구성 인구 비 연도별 중앙", r.groupby(level=0).median().round(4).to_dict(), "범위", round(float(r.min()), 4), round(float(r.max()), 4))
assert r.between(0.9, 1.1).all(), "총인구와 구성 인구 차 10% 초과"
P = P.merge(r.rename("adj").reset_index(), on=["year", "sigungu_cd"]); P["pop"] = P.population * P.adj
D = A[A.disease == "쯔쯔가무시증"]
cases = D.groupby(["year", "sigungu_cd"]).cases.sum().rename("cases")
Kc = D[D.age != "연령미상"].groupby(["year", "sex", "age"]).cases.sum().rename("k").reset_index()
N = P.groupby(["year", "sex", "age"])["pop"].sum().rename("n").reset_index(); R = Kc.merge(N, on=["year", "sex", "age"]); R["rate"] = R.k / R.n
assert len(R) == 15 * 16
R.to_csv(os.path.join(SEL, "E_전국율_SCRT.csv"), index=False, encoding="utf-8-sig")
def Esum(rate_df, on):
    E = P.merge(rate_df, on=on); E["e"] = E["pop"] * E.rate; return E.groupby(["year", "sigungu_cd"]).e.sum()
E_raw = Esum(R[["year", "sex", "age", "rate"]], ["year", "sex", "age"])
Ra = Kc.groupby(["year", "age"]).k.sum().reset_index().merge(N.groupby(["year", "age"]).n.sum().reset_index(), on=["year", "age"]); Ra["rate"] = Ra.k / Ra.n
E_age = Esum(Ra[["year", "age", "rate"]], ["year", "age"])
R15 = R[R.year == 2015][["sex", "age", "rate"]]
E_fix = Esum(R15, ["sex", "age"])
X = base.set_index(["year", "sigungu_cd"]).join(cases).join(E_raw.rename("E_raw")).join(E_age.rename("E_age_raw")).join(E_fix.rename("E_fix2015")).reset_index()
X["cases"] = X.cases.fillna(0)
assert len(X) == 229 * 15 and (X.cases % 1 == 0).all()
nat = D.groupby("year").cases.sum(); assert (X.groupby("year").cases.sum() == nat).all(), "시군구 합 ≠ 전국 신고 합"
rs = lambda c: X[c] * X.year.map(X.groupby("year").cases.sum() / X.groupby("year")[c].sum())
X["E_std"] = rs("E_raw"); X["E_age"] = rs("E_age_raw")
X["E_crude"] = X.population * X.year.map(X.groupby("year").cases.sum() / X.groupby("year").population.sum())
X["offset"] = X.population
for c in ["E_std", "E_age", "E_crude", "E_fix2015"]: assert (X[c] > 0).all(), c
S = X.groupby("year").agg(cases=("cases", "sum"), E_std=("E_std", "sum"), E_fix2015=("E_fix2015", "sum"), offset=("offset", "sum"), zero_cells=("cases", lambda s: int((s == 0).sum())))
S["unknown_age"] = D[D.age == "연령미상"].groupby("year").cases.sum().reindex(S.index).fillna(0).astype(int)
S.to_csv(os.path.join(SEL, "E_연도합_SCRT.csv"), encoding="utf-8-sig"); print(S.to_string())
X = X.sort_values(["year", "fbd_region"]).reset_index(drop=True)
X[["year", "fbd_region", "key", "sigungu_cd", "offset", "cases", "E_std", "E_age", "E_crude", "E_fix2015"]].to_csv(os.path.join(PAN, "SCRT_Estd3.csv"), index=False, encoding="utf-8-sig")
sir = X.cases / X.E_std
print(f"[99L SCRT] 행 {len(X)}, 합 {int(X.cases.sum()):,}, 0칸 {int((X.cases == 0).sum())}, SIR 분위(0,50,90,100) {np.round(np.percentile(sir, [0, 50, 90, 100]), 3)}, E_crude/E_std 범위 {np.round(np.percentile(X.E_crude / X.E_std, [0, 50, 100]), 3)}")
