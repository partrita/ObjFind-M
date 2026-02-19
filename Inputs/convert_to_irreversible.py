import cobra.flux_analysis
from cobra import Model, Metabolite, Reaction
from cobra.util.solver import set_objective

def convert_to_irreversible(cobra_model):
    """가역 반응을 두 개의 비가역 반응으로 분할합니다

    이 두 반응은 반대 방향으로 진행됩니다. 이는 모델의 모든 반응이
    양의 플럭스 값만 허용하도록 보장하며, 이는 일부 모델링 문제에 유용합니다.

    cobra_model: 제자리에서(in place) 수정될 Model 객체.

    """
    reactions_to_add = []
    coefficients = {}
    for reaction in cobra_model.reactions:
        # 반응이 역방향 전용인 경우, 정방향 반응(0으로 제한됨)은
        # 모델에 남겨집니다.
        if reaction.lower_bound < 0:
            reverse_reaction = Reaction(reaction.id + "_reverse")
            reverse_reaction.lower_bound = max(0, -reaction.upper_bound)
            reverse_reaction.upper_bound = -reaction.lower_bound
            coefficients[
                reverse_reaction] = reaction.objective_coefficient * -1
            reaction.lower_bound = max(0, reaction.lower_bound)
            reaction.upper_bound = max(0, reaction.upper_bound)
            # 방향이 서로를 인식하도록 함
            reaction.notes["reflection"] = reverse_reaction.id
            reverse_reaction.notes["reflection"] = reaction.id
            reaction_dict = {k: v * -1
                             for k, v in dict.items(reaction._metabolites)}
            reverse_reaction.add_metabolites(reaction_dict)
            reverse_reaction._model = reaction._model
            reverse_reaction._genes = reaction._genes
            for gene in reaction._genes:
                gene._reaction.add(reverse_reaction)
            reverse_reaction.subsystem = reaction.subsystem
            reverse_reaction._gene_reaction_rule = reaction.gene_reaction_rule
            reactions_to_add.append(reverse_reaction)
    cobra_model.add_reactions(reactions_to_add)
    set_objective(cobra_model, coefficients, additive=True)