# DeepVirFinder protocol script

`dvf.py` is the prediction script of the DeepVirFinder PyTorch protocol (version 1.2), from the
public repository <https://github.com/secdio/DeepVirFinder_protocol> at commit
`6bc7895b9f0cb99c352ffa234caefd04b299dc61`. That source is recorded in the original project's
source snapshot (dated 2026-07-12); on 2026-11-11 the git blob hashes of the snapshot's `dvf.py`,
`licence.md` and the twelve `models/` files were compared with that upstream commit and all matched.
The protocol is described in Mo Y, Ahlgren N, Fuhrman JA, Sun F, Hou S, Current Protocols 2026,
6(2):e70310 (doi:10.1002/cpz1.70310); the method is Ren J et al., Quantitative Biology 2020,
8(1):64-77 (doi:10.1007/s40484-019-0187-4).

**Licence.** The upstream code and models are under USC-RL v1.0: academic or non-commercial use
only; commercial use needs a licence from USC. The full text is [licence.md](licence.md), copied
unchanged from the snapshot. It applies to `dvf.py` in this directory, which is not covered by the
workflow's own licence.

**Changes.** Two changes, each marked `ViroStack change` in the code; the rest of the file is
identical to the upstream commit:

1. A failed prediction stops the run instead of being written as a row with score 0 and p-value 1.
2. The parent process limits PyTorch threads before it forks the CPU workers (a parent thread pool
   forked into many workers failed with fork EAGAIN).

Predictions are otherwise unchanged. No model weights or calibration files are bundled here: the
user obtains `models/` from the same upstream commit and registers it as `dvf_models`
([steps](../../../../docs/usage/resource-acquisition.md#dvf_models)).
