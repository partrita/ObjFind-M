# objfind_generalized.py
# 임의의 COBRA 모델에 대한 일반화된 ObjFind/CHO 스타일 Pyomo 공식화

import warnings
import pandas as pd
import numpy as np
import cobra
from cobra.util.array import create_stoichiometric_matrix
from pyomo.environ import (
    ConcreteModel, Set, Var, NonNegativeReals, Binary, Objective, minimize, Constraint, SolverFactory
)
from objfindm_mapping import objfindm_mapping
from convert_to_irreversible import convert_to_irreversible

# =========================
# 구성 (필요에 따라 수정)
# =========================
CONFIG = {
    # --- 입력 ---
    # SBML에서도 작동합니다; run_objfind가 .xml을 감지하고 cobra.io.read_sbml_model을 사용합니다
    "model_path": "iCHO2441.xml",
    "exchange_file": "C13 Exchange Rates Quadmin.xlsx",   # 행: 교환 반응 ID, 열: 실험
    "intracellular_file": "Intracellular Reactions All.xlsx",
    "mapping_file": "iCHO2441 Mapping ObjFind-M.xlsx",
    "experiment": "ATTnegative",   # 또는 "SV40positive", "SV40negative"

    # --- 목표 훅 (선택 사항) ---
    # 특정 반응에 대해 추가적인 (v - 측정값)^2 항을 원하면 여기에 ID별로 추가하세요.
    "exometabolite_targets": {
        # "BIOMASS_CHO": <숫자>,
        # "PROD_IgG": <숫자>,
    },

    # --- 모델 재정의 (선택 사항) ---
    "force_bounds": {
        "FECR": (0, 0),      # 스크립트에서 FECR을 고정합니다
        # 다른 (현재 주석 처리된) 산화환원 수송 고정을 반영하려면 추가하세요:
        # "NADPHtru": (0, 0),
        # "NADPHtxu": (0, 0),
        # "NADHtpu": (0, 0),
        # "NADHtru": (0, 0),
        # "NADPtru": (0, 0),
        # "NADPtxu": (0, 0),
        # "NADtm":   (0, 0),
        # "NADtn":   (0, 0),
        # "NADtru":  (0, 0),
        # "NADtx":   (0, 0),
    },

    # 교환 반응을 시트의 측정된 플럭스로 정확히 설정 (존재하는 경우 *_reverse 처리)
    "fix_exchange_to_measurement": True,

    # 간결성 제한 (당신은 100을 사용했습니다)
    "flux_sum_max": 100.0,

    # 솔버 (여전히 NEOS_EMAIL 환경 변수를 설정할 수 있습니다; 이것은 단지 로컬 솔버 이름을 선택합니다)
    "solver": "ipopt",

    # 출력
    "output_excel": "ObjFind_iCHO2441_Results.xlsx",
}

# ====== 유틸리티 ======
def rxn_index_map(model):
    """반응 ID -> 인덱스 (S의 열)."""
    return {rxn.id: j for j, rxn in enumerate(model.reactions)}

def safe_get_idx(rxn_to_idx, rxn_id):
    """인덱스를 반환하거나 없으면 None을 반환."""
    return rxn_to_idx.get(rxn_id, None)

def apply_forced_bounds(model, force_bounds: dict):
    present_ids = {r.id for r in model.reactions}
    for rid, (lb, ub) in force_bounds.items():
        if rid not in present_ids:
            warnings.warn(f"강제 경계 건너뜀 (반응 찾을 수 없음): {rid}")
            continue
        rxn = model.reactions.get_by_id(rid)
        rxn.bounds = (float(lb), float(ub))

def fix_exchanges_from_sheet(model, exchange_df, experiment):
    """교환 반응(들)을 측정된 플럭스로 설정합니다. 분할된 가역 명명법(<id> 및 <id>_reverse)을 지원합니다."""
    present_ids = {r.id for r in model.reactions}
    for rid in exchange_df.index:
        if experiment not in exchange_df.columns:
            raise ValueError(f"실험 '{experiment}'을(를) 교환 데이터 열에서 찾을 수 없습니다: {list(exchange_df.columns)}")
        val = float(exchange_df.loc[rid, experiment])
        # 정방향 (수출)은 비가역 모델에서 음수가 아님
        if rid in present_ids:
            model.reactions.get_by_id(rid).bounds = (max(0.0, val), max(0.0, val))
        # 역방향 (수입)은 종종 <id>_reverse로 저장됨
        rev = f"{rid}_reverse"
        if rev in present_ids:
            model.reactions.get_by_id(rev).bounds = (max(0.0, -val), max(0.0, -val))


# ====== 메인 실행기 ======
def run_objfind(config: dict):
    # --- 입력 로드 ---
    GEM = cobra.io.load_json_model(config["model_path"]) if config["model_path"].lower().endswith(".json") \
        else cobra.io.read_sbml_model(config["model_path"])

    exchange_df = pd.read_excel(config["exchange_file"], index_col=0)
    intracellular_df = pd.read_excel(config["intracellular_file"], index_col=0)
    mapping_table = pd.read_excel(config["mapping_file"], index_col=0)
    experiment = config["experiment"]
    flux_sum_max = float(config["flux_sum_max"])

    # --- 비가역 모델로 정규화 (네트워크 불가지론적) ---
    convert_to_irreversible(GEM)

    # --- 화학양론 행렬 및 인덱스 맵 구축 ---
    S = create_stoichiometric_matrix(GEM, array_type='dense', dtype=float)
    m, n = S.shape
    rid_to_idx = rxn_index_map(GEM)

    # --- 교환 및 강제 경계 적용 ---
    if config.get("fix_exchange_to_measurement", True):
        fix_exchanges_from_sheet(GEM, exchange_df, experiment)
    if config.get("force_bounds"):
        apply_forced_bounds(GEM, config["force_bounds"])

    # --- 매핑 아티팩트 구축 (네트워크 불가지론적; 매퍼 연결) ---
    mapping_art = objfindm_mapping(
        GEM=GEM,
        mapping_table=mapping_table,
        intracellular_data=intracellular_df,
        experiment=experiment
    )

    # 안전한 기본값으로 압축 해제
    lb = np.array(mapping_art.get("lowerbounds", [0.0]*n), dtype=float)
    ub = np.array(mapping_art.get("upperbounds", [1e6]*n), dtype=float)
    # 비가역 모델에서는 v >= 0 이므로 0 이상으로 클리핑
    lb = np.maximum(lb, 0.0)
    ub = np.maximum(ub, 0.0)

    # 목표 조각들
    ser_irrev_idx = mapping_art.get("series_irreversible_indices", [])
    ser_irrev_c13 = mapping_art.get("series_irreversible_c13", [])
    ser_irrev_coef = mapping_art.get("series_irreversible_obj_coeff", [])

    ser_rev_f_idx = mapping_art.get("series_reversible_forward_indices", [])
    ser_rev_b_idx = mapping_art.get("series_reversible_backward_indices", [])
    ser_rev_c13  = mapping_art.get("series_reversible_c13", [])
    ser_rev_coef = mapping_art.get("series_reversible_obj_coeff", [])

    parallel_reactions = mapping_art.get("parallel_reactions", [])  # dict 리스트

    # --- 외부 대사체 적합 목표 (네트워크 불가지론적) ---
    # 예: {"Biomass": 0.05, "Product": 0.01}
    exo_targets = config.get("exometabolite_targets", {})
    exo_terms = []
    for r_id, measured in exo_targets.items():
        j = safe_get_idx(rid_to_idx, r_id)
        if j is None:
            warnings.warn(f"외부 대사체 목표 건너뜀; 모델에 반응 없음: {r_id}")
            continue
        exo_terms.append((j, float(measured)))

    # --- Pyomo 모델 ---
    model = ConcreteModel()
    model.i = Set(initialize=range(m))
    model.j = Set(initialize=range(n))

    # 결정 변수
    model.v = Var(model.j, within=NonNegativeReals)   # 비가역 플럭스 >= 0
    model.c = Var(model.j)                            # 라그랑주 정상성 변수
    model.u1 = Var(model.i)                           # 질량 균형에 대한 쌍대 변수
    model.u2 = Var(model.j, within=NonNegativeReals)  # 상한에 대한 쌍대 변수
    model.u3 = Var(model.j, within=NonNegativeReals)  # 하한에 대한 쌍대 변수
    model.u4 = Var(within=NonNegativeReals)           # 간결성 스칼라

    # (바이너리 및 보조 변수는 템플릿과의 동등성을 위해 유지됨; 아래에서 모두 사용되지는 않음)
    model.delta  = Var(model.j, within=Binary)
    model.c_abs  = Var(model.j, within=NonNegativeReals)
    model.z      = Var(model.j, within=Binary)

    model.series_irrev_sum = Var()
    model.series_rev_sum = Var()
    model.parallel_sum = Var()
    model.exometabolomics_sum = Var()

    # 이차 조각들
    if ser_irrev_idx:
        model.series_irreversible = Constraint(
            expr=model.series_irrev_sum == sum(
                coef * (model.v[j] - c13)**2
                for coef, j, c13 in zip(ser_irrev_coef, ser_irrev_idx, ser_irrev_c13)
            )
        )
    else:
        model.series_irreversible = Constraint(expr=model.series_irrev_sum == 0)

    if ser_rev_f_idx:
        model.series_reversible = Constraint(
            expr=model.series_rev_sum == sum(
                coef * (model.v[jf] - model.v[jb] - c13)**2
                for coef, jf, jb, c13 in zip(ser_rev_coef, ser_rev_f_idx, ser_rev_b_idx, ser_rev_c13)
            )
        )
    else:
        model.series_reversible = Constraint(expr=model.series_rev_sum == 0)

    if parallel_reactions:
        model.parallel = Constraint(
            expr=model.parallel_sum == sum(
                pr['MILP Coefficent'] * (
                    sum(model.v[idx] / dirn for idx, dirn in zip(pr['Model Indices'], pr['Model Directionality']))
                    - pr['MEDIAN']
                )**2
                for pr in parallel_reactions
            )
        )
    else:
        model.parallel = Constraint(expr=model.parallel_sum == 0)

    # 외부 대사체 적합 항 (반응 ID 별)
    if exo_terms:
        model.exometabolomics = Constraint(
            expr=model.exometabolomics_sum == sum(
                (model.v[j] - meas)**2 for j, meas in exo_terms
            )
        )
    else:
        model.exometabolomics = Constraint(expr=model.exometabolomics_sum == 0)

    # 목표 함수
    model.objective = Objective(
        expr = model.series_irrev_sum + model.series_rev_sum + model.parallel_sum + model.exometabolomics_sum,
        sense = minimize
    )

    # 질량 균형 S v = 0
    def mass_balance_rule(model, i):
        return sum(S[i, j] * model.v[j] for j in model.j) == 0.0
    model.mass_balance = Constraint(model.i, rule=mass_balance_rule)

    # 쌍대 형식을 통한 경계
    def flux_lb(model, j): return model.v[j] >= lb[j]
    def flux_ub(model, j): return model.v[j] <= ub[j]
    model.flux_lb = Constraint(model.j, rule=flux_lb)
    model.flux_ub = Constraint(model.j, rule=flux_ub)

    # c는 [0,1] 범위 (쌍대 관계에 필요한 경우)
    model.c_min = Constraint(model.j, rule=lambda m, j: m.c[j] >= 0)
    model.c_max = Constraint(model.j, rule=lambda m, j: m.c[j] <= 1)

    # 정상 라그랑주: c[j] = u1^T*Scol + u2[j] - u3[j] + u4
    def stationary_lagrangian(model, j):
        return model.c[j] == sum(model.u1[i] * S[i, j] for i in model.i) + model.u2[j] - model.u3[j] + model.u4
    model.stationary_lagrangian = Constraint(model.j, rule=stationary_lagrangian)

    # 간결성 제한: sum v <= flux_sum_max
    model.sum_flux = Constraint(expr=sum(model.v[j] for j in model.j) <= flux_sum_max)

    # 쌍대 목표 항등식 (강한 쌍대성을 강제하는 경우)
    model.dual_obj = Constraint(
        expr=sum(model.c[j] * model.v[j] for j in model.j)
            == flux_sum_max * model.u4 + sum(model.u2[j] * ub[j] - model.u3[j] * lb[j] for j in model.j)
    )

    # c의 정규화 (스크립트와 동일)
    model.sum_abs_c = Constraint(expr=sum(model.c[j] for j in model.j) == 1)

    # --- 풀기 ---
    solver = config.get("solver", "ipopt")
    opt = SolverFactory(solver)
    results = opt.solve(model)
    # 선택 사항: results.solver.termination_condition 확인

    # --- 결과 수집 ---
    rxn_list = [r.id for r in GEM.reactions]
    fluxes = [float(model.v[j]()) for j in range(n)]
    coeffs = [float(model.c[j]()) for j in range(n)]

    df_flux = pd.DataFrame({"Reaction": rxn_list, f"{experiment} Flux": fluxes})
    df_coef = pd.DataFrame({"Reaction": rxn_list, f"{experiment} Coefficient": coeffs})


    # 저장
    with pd.ExcelWriter(config["output_excel"], engine="xlsxwriter") as writer:
        df_coef.to_excel(writer, sheet_name="Coefficients", index=False)
        df_flux.to_excel(writer, sheet_name="Fluxes", index=False)

    print(f"해결됨. 목표값 = {float(model.objective())}")
    # 상위 계수 표시
    top_n = 10
    print("\n상위 계수:")
    print(
        df_coef.sort_values(by=f"{experiment} Coefficient", ascending=False)
            .head(top_n)
            .to_string(index=False)
    )
    print(f"결과가 다음 위치에 저장됨: {config['output_excel']}")
    return df_coef, df_flux, results


# ====== 직접 실행되는 경우 실행 ======
if __name__ == "__main__":
    run_objfind(CONFIG)
