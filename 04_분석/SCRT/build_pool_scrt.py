#!/usr/bin/env python3
# Part of the public analysis code for scrub typhus notifications in Korean districts, 2011-2025 (MIT licence). Inputs are read from environment variables; see README.md.
import os, hashlib, sqlite3, unicodedata
import numpy as np, pandas as pd
NFC = lambda s: unicodedata.normalize("NFC", str(s))
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); PAN = os.path.join(ROOT, "02_패널"); GT = os.path.join(HERE, "gate"); os.makedirs(os.path.join(GT, "tables"), exist_ok=True)
HW = os.environ["ST_PROJECT"]; DB = os.environ["ST_REF_DATASET"]
GPT = os.path.dirname(os.path.dirname(DB))
CANON = os.path.join(GPT, "00_재구축_원자료_GPT버전", "재분석", "통합자료", "01_공변량_229x2011_2024.csv")
ASOS = os.path.join(GPT, "00_재구축_원자료_GPT버전", "원본수집_GPT버전", "기후_추가원자료_GPT버전", "asos_daily_2011_2025.parquet")
STN = os.path.join(HW, "01_데이터", "climate", "kma_stn_list.csv"); PTS = os.path.join(HW, "01_데이터", "climate", "district_points_229.csv")
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
h0 = sha(DB); m0 = os.stat(DB).st_mtime; LOG = []
con = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
M = {"urban_population_share": "urban_population_share", "physicians_per_1000": "physicians_per_1000", "sex_ratio": "sex_ratio", "fiscal_independence": "fiscal_independence", "pop80_share": "pop80_share",
     "hit_and_run_rate": "hit_and_run_rate", "traffic_culture_index": "traffic_culture_index", "fires_per_10000": "fires_per_10000",
     "basic_livelihood_rate": "basic_livelihood_rate", "tertiary_educated_share": "tertiary_educated_share", "genhosp_per100k": "general_hospitals_per_100k",
     "moderate_pa_rate": "moderate_pa_rate", "walking_rate": "walking_practice_rate", "farm_pop_share": "farm_population_share_ward0", "old_housing_share": "old_housing_share"}
cols = ",".join(f'"{v}_raw"' for v in M.values())
D = pd.read_sql(f'select tag, year, fbd_region, sigungu_cd, {cols} from disease_panel where year between 2011 and 2024', con); D["fbd_region"] = D.fbd_region.map(NFC)
D["sigungu_cd"] = D.sigungu_cd.astype(str).str.replace(r"\.0$", "", regex=True)
E = pd.read_csv(os.path.join(PAN, "SCRT_Estd3.csv"), encoding="utf-8-sig", dtype={"sigungu_cd": str}); E["fbd_region"] = E.fbd_region.map(NFC)
assert len(E) == 229 * 15
P = E[["year", "fbd_region", "sigungu_cd", "offset", "cases"]].rename(columns={"cases": "scrt_cases", "offset": "scrt_pop"}).copy()
for k, v in M.items():
    c = v + "_raw"; ok = D.groupby("tag")[c].apply(lambda s: s.notna().sum() == 3206); tags = list(ok[ok].index)
    if k == "genhosp_per100k" and not tags: raise SystemExit(f"{k}: 229×14 모두 있는 태그 없음")
    assert tags, (k, "229×14 모두 있는 태그 없음")
    W = D[D.tag.isin(tags)].pivot_table(index=["year", "fbd_region"], columns="tag", values=c)
    spread = float((W.max(1) - W.min(1)).abs().max()); assert spread < 1e-9, (k, spread)
    s = W.iloc[:, 0].rename(k); P = P.merge(s.reset_index(), on=["year", "fbd_region"], how="left", validate="one_to_one"); LOG.append(f"{k}<-{c} 태그 {len(tags)}개(대표 {tags[0]}) 태그 간 최대차 {spread}")
C = pd.read_csv(CANON, encoding="utf-8-sig", dtype={"sigungu_cd": str}); C["sigungu_cd"] = C.sigungu_cd.str.replace(r"\.0$", "", regex=True)
assert set(C.sigungu_cd) == set(P.sigungu_cd), set(C.sigungu_cd) ^ set(P.sigungu_cd)
L = C[["year", "sigungu_cd"]].assign(forest_share=C.forest_area, paddy_share=C.paddy_field_area, upland_share=C.upland_field_dry_field_area)
L["farmland_share"] = L.paddy_share + L.upland_share
P = P.merge(L, on=["year", "sigungu_cd"], how="left", validate="one_to_one"); LOG.append(f"지목 면적 비율 ← {os.path.basename(CANON)} (forest_area·paddy_field_area·upland_field_dry_field_area, %)")
NONCLIM = list(M) + ["forest_share", "paddy_share", "upland_share", "farmland_share"]
P = P.sort_values(["fbd_region", "year"]).reset_index(drop=True)
n25 = int(P.loc[P.year == 2025, NONCLIM].isna().sum().sum())
P[NONCLIM] = P.groupby("fbd_region")[NONCLIM].ffill()
LOG.append(f"2025 이월(LOCF): 비기후 {len(NONCLIM)}변수 × 229 = {n25}칸(2024 값)")
A = pd.read_parquet(ASOS); A["year"] = A.date.dt.year; A["m"] = A.date.dt.month
A["precipitation"] = A.precipitation.fillna(0.0)
A = A[A.avg_temp.notna()]
def seas(ms, nm, need):
    S = A[A.m.isin(ms)].groupby(["station", "year"]).agg(n=("avg_temp", "size"), t=("avg_temp", "mean"), p=("precipitation", "sum")).reset_index()
    S = S[S.n >= need]; return S.rename(columns={"t": f"{nm}_temp", "p": f"{nm}_precip"})[["station", "year", f"{nm}_temp", f"{nm}_precip"]]
AU = seas([9, 10, 11], "autumn", 85); SU = seas([6, 7, 8], "summer", 85)
ST = pd.read_csv(STN, encoding="utf-8-sig"); ST = ST[ST.stn.isin(A.station.unique())]
PT = pd.read_csv(PTS, encoding="utf-8-sig"); PT["fbd_region"] = PT.fbd_region.map(NFC)
miss = set(P.fbd_region) - set(PT.fbd_region); assert not miss, miss
def hav(la1, lo1, la2, lo2):
    la1, lo1, la2, lo2 = map(np.radians, (la1, lo1, la2, lo2)); a = np.sin((la2 - la1) / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin((lo2 - lo1) / 2) ** 2; return 6371 * 2 * np.arcsin(np.sqrt(a))
rows = []
for (yr), g in AU.merge(SU, on=["station", "year"], how="outer").groupby("year"):
    g = g.merge(ST[["stn", "lat", "lon"]], left_on="station", right_on="stn")
    for _, p in PT.iterrows():
        out = {"year": yr, "fbd_region": p.fbd_region}
        for v in ["autumn_temp", "autumn_precip", "summer_precip"]:
            h = g[g[v].notna()]; d = hav(p.lat, p.lon, h.lat.values, h.lon.values); o = np.argsort(d)[:5]; w = 1 / np.maximum(d[o], 1.0) ** 2
            out[v] = float((h[v].values[o] * w).sum() / w.sum()); out[v + "_nearest_km"] = float(d[o].min())
        rows.append(out)
CL = pd.DataFrame(rows)
P = P.merge(CL[["year", "fbd_region", "autumn_temp", "autumn_precip", "summer_precip"]], on=["year", "fbd_region"], how="left", validate="one_to_one")
LOG.append(f"기후 IDW(거리 제곱 역수, 가까운 5 관측소, 계절 85일 이상 관측) ← {os.path.basename(ASOS)} 관측소 {ST.shape[0]}곳; 가장 가까운 관측소 거리 중앙 {CL.autumn_temp_nearest_km.median():.1f} km, 최대 {CL.autumn_temp_nearest_km.max():.1f} km")
assert len(P) == 229 * 15 and P.fbd_region.nunique() == 229 and not P.duplicated(["year", "fbd_region"]).any()
miss = P.isna().sum(); assert miss.sum() == 0, miss[miss > 0]
for c in NONCLIM + ["autumn_temp", "autumn_precip", "summer_precip"]:
    s = P.groupby("fbd_region")[c]; nb = (s.shift(1) + s.shift(-1)) / 2; v = P[c]; k = ((v < 0.2 * nb) | (v > 5 * nb)) & nb.notna() & (nb.abs() > 1e-9)
    LOG.append(f"{c}: 범위 {v.min():.3f}~{v.max():.3f} · 이웃 연도 대비 20%↓·5배↑ 칸 {int(k.sum())}")
P = P.sort_values(["year", "fbd_region"]).reset_index(drop=True)
P.drop(columns=["sigungu_cd"]).to_csv(os.path.join(PAN, "EXT_canonical_pool_SCRT.csv"), index=False, encoding="utf-8-sig")
con.close(); h1 = sha(DB); m1 = os.stat(DB).st_mtime
open(os.path.join(GT, "G00_base_hash.txt"), "w").write(f"기준 SQLite {DB}\n전 sha256={h0} mtime={m0}\n후 sha256={h1} mtime={m1}\n같음={h0 == h1 and m0 == m1}\n")
open(os.path.join(GT, "tables", "G00_pool_build_log.txt"), "w").write("\n".join(LOG) + "\n")
print("\n".join(LOG)); print("풀", P.shape, "기준 파일 해시 전후 같음:", h0 == h1 and m0 == m1)
print(P[["scrt_cases", "forest_share", "farmland_share", "farm_pop_share", "autumn_temp", "autumn_precip", "summer_precip"]].describe().round(2).to_string())
