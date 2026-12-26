"""Client-side IPv4-first socket bootstrap for Google Colab / HuggingFace / ColabFold TLS endpoints.

When prepended to ``PYTHONPATH`` by ``craftbio_struct.colab_submit`` (or ``scripts/craftbio_colab_submit.py``),
this ``sitecustomize`` module keeps standard socket behavior while filtering ``AF_UNSPEC`` resolution
to ``AF_INET`` (IPv4) so Linux hosts without outbound IPv6 routing do not fail with
``[Errno 13] Permission denied`` against dynamic ``*.prod.r.colab.dev`` or ``huggingface.co`` endpoints.

// SCOPE-GUARD: Client-side process-local DNS family preference only; zero system/host modifications.
"""

from __future__ import annotations

import socket

_orig_getaddrinfo = socket.getaddrinfo


def _ipv4_preferred_getaddrinfo(
    host: object,
    port: object,
    family: int = 0,
    type: int = 0,
    proto: int = 0,
    flags: int = 0,
) -> list[tuple[socket.AddressFamily, socket.SocketKind, int, str, tuple[object, ...]]]:
    if family in (0, socket.AF_UNSPEC):
        try:
            res = _orig_getaddrinfo(host, port, socket.AF_INET, type, proto, flags)
            if res:
                return res
        except OSError:
            pass
    return _orig_getaddrinfo(host, port, family, type, proto, flags)


socket.getaddrinfo = _ipv4_preferred_getaddrinfo  # type: ignore[assignment]
