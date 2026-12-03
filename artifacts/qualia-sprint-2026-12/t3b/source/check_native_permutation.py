"""Witness that native FP64 ranking can depend on order within one histogram."""

import json

import torch

import replay_tc_t_cosine_validation_panels as ranking


def run():
    model = ((torch.zeros((2, 1), dtype=torch.float64),), (torch.zeros(2, dtype=torch.float64),))
    pool = (torch.tensor([[-1.0]] * 5 + [[1.0]], dtype=torch.float64), torch.zeros(6, dtype=torch.long))
    basis = torch.tensor([[2.0 ** 80], [-(2.0 ** 80)], [1.0]], dtype=torch.float32).double()
    cases = []
    for indices, expected in (([0, 1, 2], [5, 0, 1, 2, 3]), ([0, 2, 1], [0, 1, 2, 3, 4])):
        features = basis[indices]
        direction, _ = ranking.cosine.validation_direction(model, (features, torch.zeros(3, dtype=torch.long)))
        exact = ranking.fused.fused_rank(model[0], direction, ranking.fused.fused_prepare(model, pool), 5).tolist()
        if exact != expected:
            raise ArithmeticError("native summation-order witness did not reproduce")
        cases.append(dict(ordered_validation_ids=indices, returned_slots=exact,
                          direction_weight=direction[0][0].flatten().tolist()))
    return dict(torch=torch.__version__, validation_feature_words=basis.flatten().tolist(), cases=cases)


if __name__ == "__main__":
    torch.set_num_threads(1)
    with torch.no_grad():
        print(json.dumps(run(), indent=2, allow_nan=False))
