#!/usr/bin/env python3
# Part of the public analysis code for scrub typhus notifications in Korean districts, 2011-2025 (MIT licence). Inputs are read from environment variables; see README.md.
import os, json, hashlib
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); PAN = os.path.join(ROOT, "02_패널")
POOL = "EXT_canonical_pool_SCRT.csv"
P = pd.read_csv(os.path.join(PAN, POOL), encoding="utf-8-sig"); assert len(P) == 229 * 15 and P.notna().all().all()
FORCED = ["urban_population_share", "physicians_per_1000", "sex_ratio", "fiscal_independence", "pop80_share"]
NEG = ["hit_and_run_rate", "traffic_culture_index", "fires_per_10000"]
SENS = ["paddy_share", "upland_share", "summer_precip", "walking_rate", "old_housing_share"]
HYP = ["forest_share", "farmland_share", "farm_pop_share", "autumn_temp", "autumn_precip",
       "moderate_pa_rate", "basic_livelihood_rate", "tertiary_educated_share", "genhosp_per100k"]
X = lambda L: ["ext__" + v for v in L]; XK = lambda v: "ext__" + v
EXPECT = {
 "forest_share": "+ (임야 면적 비율: 털진드기 유충·설치류 숙주의 숲 가장자리·풀숲 서식지 → 노출 기회)",
 "farmland_share": "+ (논·밭 면적 비율: 농경지 둑·밭 가장자리 털진드기 서식, 가을 수확 작업 노출)",
 "farm_pop_share": "+ (농가인구 비율: 농작업 종사 인구 = 반복 야외 노출 집단)",
 "autumn_temp": "+ (9–11월 평균기온: 유충 활동 기간·숙주 접촉 계절 연장; 대안 − = 북방 L. pallidum 우세 지역 — 결과 전 양측 해석으로 고정)",
 "autumn_precip": "+ (9–11월 강수: 토양 습도 → 유충 생존; 대안 − = 강우일 야외 작업 감소 — 결과 전 양측 해석으로 고정)",
 "moderate_pa_rate": "+ (중강도 이상 신체활동 실천율: 야외 활동 노출의 대리지표, 주 가설 아님)",
 "basic_livelihood_rate": "+ (기초생활 수급률: 박탈·노인 농업 인구·보호 행동 부족; 대안 − = 진단·신고 접근 장벽)",
 "tertiary_educated_share": "- (대졸 이상 비율: 보호 행동(긴 옷·기피제)·비농업 직종)",
 "genhosp_per100k": "+ (종합병원 10만 명당: 진단 검사·신고 기회(확인 편향); 대안 − = 조기 치료)",
}
SETS = {"S1_narrative_full": X(HYP),
        "S2_vector_habitat": X(["forest_share", "farmland_share", "autumn_temp", "autumn_precip"]),
        "S3_agricultural_exposure": X(["farmland_share", "farm_pop_share", "moderate_pa_rate"]),
        "S4_social_care": X(["basic_livelihood_rate", "tertiary_educated_share", "genhosp_per100k"]),
        "S5_autumn_climate": X(["autumn_temp", "autumn_precip"]),
        "S6_land_people": X(["forest_share", "farmland_share", "farm_pop_share", "basic_livelihood_rate", "tertiary_educated_share"])}
pov = [{"year": 2023, "fbd_region": "경상남도창원시", "population": 1009038, "source": "KOSIS DT_1YL20651E 2023 통합창원시 계(교정 인구 ~/sk_popfix)"}]
_E = pd.read_csv(os.path.join(PAN, "SCRT_Estd3.csv"), encoding="utf-8-sig")
pov += [{"year": 2025, "fbd_region": r, "population": float(v), "source": "기준 SQLite region_year 2025 population"} for r, v in zip(_E[_E.year == 2025].fbd_region, _E[_E.year == 2025].offset)]
assert len(pov) == 230
allv = ["scrt_cases", "scrt_pop"] + FORCED + NEG + SENS + HYP
LAB_M = "sex-and-age-standardised expected notifications, 2 sexes x 8 age bands (national scrub typhus notification rates by sex and age, same year; district resident population by sex and age), rescaled so that annual expected equals observed totals, 2011-2025"
WIN = {"W1_2011-15": [2011, 2015], "W2_2016-19": [2016, 2019], "W3_2020-25": [2020, 2025]}
def make():
    return {
     "tag": "SCRT", "outcome_column": "ext__scrt_cases",
     "outcome_label_en": "Notified scrub typhus cases by district of residence (Korea Disease Control and Prevention Agency notifiable disease surveillance, annual)",
     "disease_en": "Scrub typhus notifications", "disease_ko": "쯔쯔가무시증 신고(질병청 법정감염병, 거주지)",
     "pathway": "감염병 역학 경로: 매개체 서식지(임야·농경지)·농업 노출(농가인구)·가을 기후(기온·강수)·야외 활동·박탈·교육·진단 접근. 체육 세트 미사용.",
     "selection_basis": "사전 정의된 종속변수(쯔쯔가무시증 신고)",
     "offset": "ext__scrt_pop", "exclude_years": [],
     "forced": X(FORCED), "negative_controls": X(NEG),
     "offset_E_column": "E_std", "offset_E_file": "SCRT_Estd3.csv", "offset_E_label": LAB_M,
     "graph": "593-edge contact graph, ST_GRAPH=04_분석/SCRT/graph_593.graph",
     "population_override": pov, "sensitivity_only_extra": X(SENS),
     "version": "std3 infectious-disease pathway (scrub typhus notifications: vector habitat, agricultural exposure, autumn climate, deprivation and diagnostic access), 2011-2025",
     "fixed_on": "2026-11-27 (공변량 모형 적합 전 고정; 열람한 것 = E 빌더 출력(연도 합·SIR 분위)과 풀 기술통계뿐, 계수 미열람)",
     "sets": SETS, "transform": {XK(v): "none" for v in FORCED + NEG + SENS + HYP},
     "expected_direction": {XK(k): v for k, v in EXPECT.items()},
     "evidence": {XK(k): "근거 문헌은 S04 정독 단계에서 확정(적합 전에는 방향과 기전만 고정)" for k in HYP},
     "rules": {"likelihood": "forced-only 모형 WAIC 낮은 쪽(Poisson/NB)", "set_choice": "WAIC 최소, 4 이내면 변수 적은 세트", "credible": "95% CrI 1 제외", "vif_drop": 10, "vif_action": "drop", "multiverse_specs": 100,
               "main_set": "S1_narrative_full",
               "main_model_note": "주모형 = S1_narrative_full(가설 9 + 강제통제 5). 세트를 다시 바꾸지 않음. VIF>10 후보는 80이 반복 제거.",
               "years": [2011, 2025], "windows": WIN, "covid_post_from": 2020, "windows_note": "시리즈 표준 3창(결과 전 고정), 마지막 창 2020–2025."},
     "note": "SCRT = 질병청 법정감염병 쯔쯔가무시증 신고(거주지 시군구, 확진+의사환자 신고 전수 집계표). 2011–2024 비기후 공변량 원값, 2025는 2024 값 이월(기후·결과·인구는 2025 원값). 연령미상 신고 0건.",
     "extra_columns": {"ext__" + v: [POOL, v] for v in allv}}
OUT = {}
VERS = {
 "std3": None,
 "y24": ("민감도: 2011–2024(2025 제외, 공변량 이월 없는 기간)", {"exclude_years": [2025]}),
 "s577": ("민감도: 그래프만 queen 577", {}),
 "s2": ("민감도: 80세 이상 비율 강제통제 없음", {"forced": X(FORCED[:4])}),
 "sc": ("민감도: 비표준화(조) E(인구 × 전국 연도 율)", {"offset_E_column": "E_crude", "offset_E_label": "crude E (population x national annual rate)"}),
 "s8": ("민감도: 연령만 표준화 E(성 미구분, 8구간)", {"offset_E_column": "E_age", "offset_E_label": "age-only standardised E"}),
 "fix15": ("민감도: 2015 성×연령 율 고정 E(연도 재척도 없음)", {"offset_E_column": "E_fix2015", "offset_E_label": "sex-and-age standardised E with 2015 national rates fixed (no annual rescaling)"}),
 "x2021": ("민감도: 2020–2021 제외(코로나19 시기 진료·신고 변화)", {"exclude_years": [2020, 2021]}),
}
for ver, spec in VERS.items():
    j = make()
    if spec:
        j["sens_note"] = spec[0]; j.update(spec[1])
    OUT[ver] = j
H = []
for ver, j in OUT.items():
    fp = os.path.join(HERE, f"sets_SCRT_{ver}.json"); json.dump(j, open(fp, "w"), ensure_ascii=False, indent=1)
    H.append(f"sets_SCRT_{ver}.json sha256={hashlib.sha256(open(fp, 'rb').read()).hexdigest()}")
rows = [dict(variable=XK(v), role="hypothesis", expected_direction=EXPECT[v], in_S1=True) for v in HYP] + [dict(variable=XK(v), role="forced_control", expected_direction="통제(방향 가설 없음)", in_S1=True) for v in FORCED] + \
       [dict(variable=XK(v), role="negative_control", expected_direction="0(연관 없음 기대)", in_S1=False) for v in NEG] + [dict(variable=XK(v), role="sensitivity_only", expected_direction="민감도 전용", in_S1=False) for v in SENS]
hp = os.path.join(HERE, "hypothesis_table_SCRT.csv"); pd.DataFrame(rows).to_csv(hp, index=False, encoding="utf-8-sig")
H.append("hypothesis_table_SCRT.csv sha256=" + hashlib.sha256(open(hp, "rb").read()).hexdigest())
open(os.path.join(HERE, "sets_SCRT_hash_before_fit.txt"), "w").write("# sets_SCRT json and hypothesis table SHA-256, before fitting\n" + "\n".join(H) + "\n")
print("\n".join(H))
