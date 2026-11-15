# DeepVirFinder protocol: what the workflow ships

The prediction script `dvf.py` of the DeepVirFinder PyTorch protocol (version 1.2) comes from the
public repository <https://github.com/secdio/DeepVirFinder_protocol> at commit
`6bc7895b9f0cb99c352ffa234caefd04b299dc61`. It is **not redistributed** here (USC-RL v1.0, below).
The user obtains it with the models from that commit
([steps](../../../../docs/usage/resource-acquisition.md#dvf_models)); before each run the rule
`prepare_dvf_script` checks the user's copy, applies our two changes and checks the result:

- `dvf.sha256`: SHA-256 of the upstream `dvf.py` of that commit (`upstream`) and of the script after
  the patch (`patched`). The patched digest equals the `dvf.py` bundled until 2026-11-16, so the script
  that runs is byte for byte the one used in the verified runs.
- `viro-stack.patch`: the two changes as a unified diff without context lines; the only upstream text it
  carries is the two lines the first change replaces.
- `models.sha256`: SHA-256 of the twelve `dvf_models` files.

That source is recorded in the original project's source snapshot (dated 2026-07-12); on 2026-11-11
the git blob hashes of the snapshot's `dvf.py`, `licence.md` and the twelve `models/` files were
compared with that upstream commit and all matched. On 2026-11-16 the snapshot's `dvf.py` (SHA-256
`upstream` above) with `viro-stack.patch` applied gave exactly the `patched` digest.
The protocol is described in Mo Y, Ahlgren N, Fuhrman JA, Sun F, Hou S, Current Protocols 2026,
6(2):e70310 (doi:10.1002/cpz1.70310); the method is Ren J et al., Quantitative Biology 2020,
8(1):64-77 (doi:10.1007/s40484-019-0187-4).

**Licence.** The upstream code and models are under USC-RL v1.0: academic or non-commercial use
only; commercial use needs a licence from USC. The full text is `licence.md` of the pinned commit
(<https://github.com/secdio/DeepVirFinder_protocol/blob/6bc7895b9f0cb99c352ffa234caefd04b299dc61/licence.md>); it is not copied here. It applies to the upstream `dvf.py`, the patched script built from it
and the models; it is not covered by the workflow's own licence.

**Changes.** Two changes, each marked `ViroStack change` in the patched code:

1. A failed prediction stops the run instead of being written as a row with score 0 and p-value 1.
2. The parent process limits PyTorch threads before it forks the CPU workers (a parent thread pool
   forked into many workers failed with fork EAGAIN).

Predictions are otherwise unchanged. A user-supplied `deepvirfinder_script` runs as given, without
the patch.
