"""Regression tests for the separate knitr-only Valgrind controls."""
import importlib
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
CLEAN = "==7== ERROR SUMMARY: 0 errors from 0 contexts (suppressed: 0 from 0)\n"
TLS = """==7== 352 bytes in 1 blocks are possibly lost in loss record 1 of 1
==7==    by 0x1: allocate_dtv
==7==    by 0x2: _dl_allocate_tls
==7==    by 0x3: pthread_create@@GLIBC_2.34
==7==    by 0x4: cli__start_thread (thread.c:54)
==7==    by 0x5: clic_start_thread (thread.c:78)
==7==    definitely lost: 0 bytes in 0 blocks
==7==    indirectly lost: 0 bytes in 0 blocks
==7==      possibly lost: 352 bytes in 1 blocks
==7== ERROR SUMMARY: 1 errors from 1 contexts (suppressed: 0 from 0)
"""


def test_only_default_knitr_control_allows_one_exact_cli_thread_stack():
    probe = importlib.import_module("valgrind_cli_probe")
    assert probe.classify(TLS, 97, disabled=False) == "cli-thread"
    for mode in (True, False):
        assert probe.classify(CLEAN, 0, disabled=mode) == "clean"
    for content, status, disabled in (
        (TLS, 97, True), (TLS, 1, False), (TLS + CLEAN, 97, False),
        (TLS.replace("cli__start_thread", "another_thread"), 97, False),
        (TLS.replace("352", "448"), 97, False),
        (TLS.replace("1 errors", "2 errors"), 97, False),
        (TLS.replace("definitely lost: 0", "definitely lost: 8"), 97, False),
        ("Invalid read of size 8\n" + TLS, 97, False), ("", 0, True),
    ):
        assert probe.classify(content, status, disabled=disabled) == "failed"
