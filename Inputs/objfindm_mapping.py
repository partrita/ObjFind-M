from typing import Dict, List, Any
import pandas as pd

def objfindm_mapping(
    GEM,
    mapping_table: pd.DataFrame,
    intracellular_data: pd.DataFrame,
    experiment: str
) -> Dict[str, Any]:
    """
    매핑 테이블과 주어진 실험에 대한 세포 내(13C) 데이터로부터
    ObjFindCHO에 필요한 모든 매핑 아티팩트를 구축합니다.

    다음을 포함하는 dict를 반환합니다:
      - reaction_ids: List[str]
      - next_flux_constrained_reactions: List[str]
      - mapping_table_out: pd.DataFrame (LB/UB/MEDIAN & 목표 계수가 추가된 mapping_table)
      - lowerbounds_dict, upperbounds_dict, medians_dict: Dict[str, float]
      - parallel_reactions: List[dict] (각 dict는 모델 이름/인덱스, 방향성, LB/UB/MEDIAN 등을 포함)
      - Pyomo 목표 구성을 위한 series_irreversible_* 및 series_reversible_* 리스트:
            series_irreversible_names, series_irreversible_indices, series_irreversible_c13, series_irreversible_obj_coeff
            series_reversible_forward_names, series_reversible_forward_indices,
            series_reversible_backward_names, series_reversible_backward_indices,
            series_reversible_c13, series_reversible_obj_coeff
      - lowerbounds, upperbounds: GEM 반응 순서대로의 List[float]
    """
    # 모델로부터 기본 리스트
    reaction_ids = [rxn.id for rxn in GEM.reactions]

    # 매핑에서 제한된 반응 ('none' 제외)
    next_flux_constrained_reactions = [x for x in list(mapping_table['Model Name']) if x != 'none']

    # 매핑에 존재하는 모든 13C 반응 이름 식별 (NaN 건너뜀)
    all_reaction_names = [x for x in list(mapping_table['Enzyme']) if str(x) != 'nan']

    # intracellular_data에 존재하는 열: *_LB, *_UB, *_MEDIAN.
    # 데이터에서 경계가 있는 기본 반응 이름 세트를 구축합니다.
    bounded_c13reactions = list(intracellular_data.columns)
    for suffix in ['_LB', '_MEDIAN', '_UB']:
        bounded_c13reactions = [i.replace(suffix, '') for i in bounded_c13reactions]
    bounded_c13reactions = list(dict.fromkeys(bounded_c13reactions))  # unique

    # 13C 반응별 블록으로 mapping_table을 분할하기 위한 인덱스
    reaction_indexes = []
    for name in all_reaction_names:
        reaction_indexes.append(list(mapping_table['Enzyme']).index(name))
    reaction_indexes.append(len(list(mapping_table['Enzyme'])))

    # 원본 코드를 반영하는 출력 컨테이너
    lowerbounds: List[Any] = []
    upperbounds: List[Any] = []
    medians: List[Any] = []
    milp_objective_coefficients: List[Any] = []
    parallel_reactions: List[dict] = []

    # 각 13C 반응을 반복하고 행별 매핑 정보를 계산
    for i, name in enumerate(all_reaction_names):
        # 이 13C 반응에 해당하는 매핑 행 세그먼트
        seg = mapping_table.iloc[reaction_indexes[i]:reaction_indexes[i + 1]][:]

        # 얼마나 많은 직렬('s') 및 독립 병렬 그룹이 존재하는지 결정
        pathways = list(seg['Pathway'])
        number_series = pathways.count('s')
        without_s = [x for x in pathways if x != 's']
        if number_series == len(pathways):
            number_independent_parallel = 0
        else:
            number_independent_parallel = max(1, len([k for k in range(len(without_s)) if without_s[k] != without_s[k - 1]]))

        # 계수는 직렬 및 병렬 그룹에 걸쳐 가중치를 분배합니다
        milp_coeff = 1.0 / float(number_series + number_independent_parallel) if (number_series + number_independent_parallel) > 0 else 0.0

        # 병렬 블록 시작을 추적하여 그룹화할 수 있도록 함
        parallel_indexes = [x for x in range(len(pathways)) if pathways[x] != pathways[x - 1]]
        parallel_indexes.insert(0, 'placeholder')

        parallel_names: List[str] = []
        parallel_directionality: List[float] = []
        parallel_reaction: dict = {}

        # 행별 처리
        for j in range(len(seg['Model Name'])):
            model_name = seg.iloc[j]['Model Name']
            pathway = seg.iloc[j]['Pathway']
            direction = seg.iloc[j]['Direction']

            # 데이터에 없거나 세포 내 데이터세트에서 경계가 없는 경우 NaN 행으로 기본 설정
            if (name not in bounded_c13reactions) or (str(pathway) == 'nan') or (str(intracellular_data.get(f'{name}_LB', {}).get(experiment, 'nan')) == 'nan'):
                lowerbounds.append('nan')
                upperbounds.append('nan')
                medians.append('nan')
                milp_objective_coefficients.append('nan')
                continue

            # 13C 반응에 대한 LB/UB/MEDIAN을 가져오고 매핑 방향에 대해 조정
            c13_lb = intracellular_data[f'{name}_LB'][experiment] * (1.0 / float(direction))
            c13_ub = intracellular_data[f'{name}_UB'][experiment] * (1.0 / float(direction))
            c13_median = intracellular_data[f'{name}_MEDIAN'][experiment] * (1.0 / float(direction))

            if pathway == 's':
                # 직렬: 방향 보정 및 최소/최대 순서 지정을 통한 직접 매핑
                lowerbounds.append(min(c13_lb, c13_ub))
                upperbounds.append(max(c13_lb, c13_ub))
                medians.append(c13_median)
                milp_objective_coefficients.append(milp_coeff)

            # 병렬 매핑: 그룹을 누적하고 나중에 합계에 대한 이차 제약을 추가
            if isinstance(pathway, str) and ('p' in pathway):
                # 이 행이 새 블록을 표시하는 경우 새 병렬 그룹 시작
                if j in parallel_indexes:
                    if parallel_reaction:  # 비어 있지 않은 경우 이전 그룹 푸시
                        parallel_reactions.append(parallel_reaction)
                    parallel_names = []
                    parallel_directionality = []
                    parallel_reaction = {}

                parallel_names.append(model_name)
                parallel_directionality.append(direction)
                parallel_reaction['Parallel Order'] = pathway
                parallel_reaction['C13 Name'] = name
                parallel_reaction['Model Names'] = parallel_names
                parallel_reaction['Model Directionality'] = parallel_directionality
                parallel_reaction['LB'] = intracellular_data[f'{name}_LB'][experiment]
                parallel_reaction['UB'] = intracellular_data[f'{name}_UB'][experiment]
                parallel_reaction['MEDIAN'] = intracellular_data[f'{name}_MEDIAN'][experiment]
                parallel_reaction['MILP Coefficent'] = milp_coeff

                # 병렬 세트의 각 구성원에 대해 경계를 구축할 때 양방향 모두 허용
                lowerbounds.append(min(c13_lb, c13_ub, -c13_lb, -c13_ub))
                upperbounds.append(max(c13_lb, c13_ub, -c13_lb, -c13_ub))
                medians.append(c13_median)
                milp_objective_coefficients.append(0)

            # 병렬 그룹의 끝에 도달하면 그룹 항목 마무리
            if (('p' in str(pathway)) and ((parallel_indexes[-1] == 'placeholder') or (parallel_indexes[-1] == j))):
                if parallel_reaction and (parallel_reaction not in parallel_reactions):
                    parallel_reactions.append(parallel_reaction)

    # LB/UB/MEDIAN에 대해 모델 반응 이름을 키로 하는 dict 구축
    lowerbounds_dict = dict(zip(next_flux_constrained_reactions, lowerbounds))
    upperbounds_dict = dict(zip(next_flux_constrained_reactions, upperbounds))
    medians_dict = dict(zip(next_flux_constrained_reactions, medians))

    # 검사/내보내기를 위해 매핑 테이블에 열 다시 첨부
    mapping_table_out = mapping_table.copy()
    mapping_table_out['LB'] = lowerbounds
    mapping_table_out['UB'] = upperbounds
    mapping_table_out['MEDIAN'] = medians
    mapping_table_out['Objective Coefficient'] = milp_objective_coefficients

    # 모델 수준 하한/상한 리스트 (GEM 반응 순서대로)
    model_lowerbounds = [rxn.lower_bound for rxn in GEM.reactions]
    model_upperbounds = [rxn.upper_bound for rxn in GEM.reactions]

    # Pyomo 목표 항에 대한 직렬 vs 가역 리스트 구축
    desired_reactions = list(mapping_table['Model Name'])
    series_irreversible_names = []
    series_reversible_forward_names = []
    series_reversible_backward_names = []
    series_irreversible_indices = []
    series_reversible_forward_indices = []
    series_reversible_backward_indices = []
    series_irreversible_c13 = []
    series_reversible_c13 = []
    series_irreversible_obj_coeff = []
    series_reversible_obj_coeff = []

    for i in range(len(desired_reactions)):
        rname = desired_reactions[i]
        c13 = medians[i]
        coeff = milp_objective_coefficients[i]

        if coeff == 'nan' or str(c13) == 'nan':
            continue

        if rname + '_reverse' in reaction_ids:
            series_reversible_forward_names.append(rname)
            series_reversible_forward_indices.append(reaction_ids.index(rname))
            series_reversible_backward_names.append(rname + '_reverse')
            series_reversible_backward_indices.append(reaction_ids.index(rname + '_reverse'))
            series_reversible_c13.append(c13)
            series_reversible_obj_coeff.append(coeff)
        else:
            series_irreversible_names.append(rname)
            series_irreversible_indices.append(reaction_ids.index(rname))
            series_irreversible_c13.append(c13)
            series_irreversible_obj_coeff.append(coeff)

    # 각 병렬 그룹에 대해 역방향 파트너 및 인덱스 추가
    for k in range(len(parallel_reactions)):
        model_names = list(parallel_reactions[k]["Model Names"])
        model_directionality = list(parallel_reactions[k]["Model Directionality"])
        # 존재하면 역방향 추가 및 반대 방향 추적
        # 무한 루프를 피하기 위해 현재 이름의 스냅샷을 반복
        orig_len = len(model_names)
        for j in range(orig_len):
            name = model_names[j]
            if name + '_reverse' in reaction_ids:
                model_names.append(name + '_reverse')
                model_directionality.append(-model_directionality[j])
        parallel_reactions[k]["Model Names"] = model_names
        parallel_reactions[k]["Model Directionality"] = model_directionality
        parallel_reactions[k]["Model Indices"] = [reaction_ids.index(nm) for nm in model_names]

    return {
        "reaction_ids": reaction_ids,
        "next_flux_constrained_reactions": next_flux_constrained_reactions,
        "mapping_table_out": mapping_table_out,
        "lowerbounds_dict": lowerbounds_dict,
        "upperbounds_dict": upperbounds_dict,
        "medians_dict": medians_dict,
        "parallel_reactions": parallel_reactions,
        "series_irreversible_names": series_irreversible_names,
        "series_irreversible_indices": series_irreversible_indices,
        "series_irreversible_c13": series_irreversible_c13,
        "series_irreversible_obj_coeff": series_irreversible_obj_coeff,
        "series_reversible_forward_names": series_reversible_forward_names,
        "series_reversible_forward_indices": series_reversible_forward_indices,
        "series_reversible_backward_names": series_reversible_backward_names,
        "series_reversible_backward_indices": series_reversible_backward_indices,
        "series_reversible_c13": series_reversible_c13,
        "series_reversible_obj_coeff": series_reversible_obj_coeff,
        "lowerbounds": model_lowerbounds,
        "upperbounds": model_upperbounds,
    }