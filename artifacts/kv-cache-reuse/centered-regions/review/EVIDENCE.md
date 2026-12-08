# Inputs for the independent review

Use checkout eda48b7fa944d70c9bf6cc8c53ad1610204168ba for the existing regional and interval helpers. The checks used Python 3.12.10, NumPy 2.5.5 and the archived native layer-zero words. The development manifest is the checkout's greedy manifest. The fourth manifest is the archived resident fourth panel. Both were checked before reading the frozen outcomes.

| Input or source | SHA-256 |
| --- | --- |
| Development manifest | a558711665e30e101d2cebd11467899133dbfe8a09ca62938c4d86124a1e727a |
| Fourth manifest | 179d3a343e9f87df880fc42d6b4def6e76204daee4578a58174f7d0a3f6c8694 |
| Regional transfer plan | ed9486e23e58671e205c3976f2c5f3de4f56abbf09e271bd9cc85e03871be041 |
| Fourth native store receipt | 4d91f054801dfbc55408770714aa7fbdc5a4987e48d86c15cfc7c960ce1ab025 |
| Centered certificate | cc688634640279bb3cb6e0fe7c75b72653beab231710674a733bbc7610d991bc |
| Regional replay | 81ea97b8c9b48c9ad12bd1f21636ec89fc35909b505f1f1c24dc37ad7b9d713d |
| Repricer used for the frozen receipts | 9c49f88d34f3d4fb8fc56a9e54879611fe6bec92536bea09f32f24687c7f847c |
| Regional development receipt | 0b8653f224ecae920061d03291ba1ec31039e0dbba9600d50be00eb3f08f39cd |
| Regional fourth receipt | 31734215c1e29de7cc4b7babf5c271d7367396771d69a18d6d17ca00fe177ede |
| Paid key development receipt | fe503a23d2a6b214240a5a0686c31e7a36a4ebfaa7ba11ec9313c5fab54e3e43 |
| Paid key fourth receipt | d769bf23c5a302e1f818cfa7ef19bb039e6b732cb840e490169d4e6009466fed |
| Composed development receipt | 5219975967dd9ab4d44a917f314c6c7d700392a4f65f7a916448f0810b3a6aa6 |
| Composed fourth receipt | 98febf54f5e86ad55c57cd9ec33005b99ee2fe93ef249977207dbb1163b8404a |
| Matched development comparison | b6b4fa5c82be6efdf26e9d6798273502d3c11e5ab9873f7919ced334183b4e62 |
| Matched fourth comparison | 4650b5b4535d00132acd11911d917663c8131ed061d391896330679e0ba0b91e |

The wrapper takes the two capture directories, two exact store directories, and two exported mass directories explicitly. It checks each mass export against the hash pinned for that history. The unchanged repricer is archived as [frozen_reprice_planes.py](../frozen_reprice_planes.py). The wrapper reruns it to obtain the originally reviewed bytes and verifies the standalone mandatory-cost correction in the published receipts. [Ledger correction](../ledger-metadata-check.json)

Run the audit with the setup below. Set `DEV_MASSES` and `FOURTH_MASSES` to the `development-masses` and `fourth-masses` folders created by the [main replay](../README.md).

```sh
rtk proxy bash "$REGIONAL/review/reproduce.sh" "$REPO" "$PYTHON" "$REGIONAL" "$PLANES" \
  "$DEV_CAPTURES" "$DEV_STORES" "$DEV_MASSES" "$FOURTH_CAPTURES" "$FOURTH_STORES" \
  "$FOURTH_MASSES" "$NEW_OUT"
```

REGIONAL contains the original regional development and transfer receipts, the two composed receipts, their comparison summaries, the frozen repricer, the centered certificate and replay, and the fourth store receipt. PLANES contains the underlying paid key development and fourth receipts. NEW_OUT is a directory that the wrapper creates. It writes the corner and ledger logs, produces the 38-call regional subsample and reruns both complete composed panels.
