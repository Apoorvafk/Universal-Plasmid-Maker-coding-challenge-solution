\
from __future__ import annotations

from dataclasses import dataclass

from .ori_finder import predict_ori_region


@dataclass(frozen=True)
class ReplicationModule:
    """
    A replication module for the constructed plasmid.

    In this coding challenge we support:
    - "host_ori": take a predicted ori region directly from the host genome input.
    - "none": no explicit module (only if you truly want this; plasmids won't replicate).

    The bundled paper discusses broad-host-range plasmids (e.g. IncQ RSF1010) that
    encode RepA/RepB/RepC and oriV. This implementation keeps the interface open
    so you can drop in a real RSF1010 minimal replicon sequence if desired.
    """
    name: str
    seq: str


def host_ori_module(host_seq: str, window: int = 2000) -> ReplicationModule:
    pred = predict_ori_region(host_seq, window=window)
    n = len(host_seq)
    s = pred.start
    e = pred.end
    if s < e:
        ori = host_seq[s:e]
    else:
        ori = host_seq[s:] + host_seq[:e]
    return ReplicationModule(name=f"host_ori_{pred.method}", seq=ori)
