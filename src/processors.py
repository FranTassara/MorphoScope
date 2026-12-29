"""
Choose the processors that a script may use.

Useful on computers that are acquiring images at the same time, or that have a
core with problems.

Author: Francisco Tassara
"""

import os
import sys
from typing import List


def use_only(processors: List[int]) -> None:
    """
    Restrict this program to some logical processors, counted from 0.

    Raises
    ------
    ValueError
        If the computer does not have those processors
    """
    available = os.cpu_count() or 1
    if not processors or min(processors) < 0 or max(processors) >= available:
        raise ValueError(f"The processors must be between 0 and {available - 1}.")

    if sys.platform == "win32":
        import ctypes
        mask = sum(1 << number for number in set(processors))
        current_process = ctypes.c_void_p(-1)
        if not ctypes.windll.kernel32.SetProcessAffinityMask(current_process, ctypes.c_size_t(mask)):
            raise ValueError(f"Windows did not accept the processors {processors}.")
    elif hasattr(os, "sched_setaffinity"):
        os.sched_setaffinity(0, set(processors))
    else:
        raise ValueError("This system does not allow choosing the processors.")


def processor_list(text: str) -> List[int]:
    """Convert "8,10" to [8, 10]."""
    return [int(number) for number in text.split(",")]
