"""Per-run recording of Python warnings that is safe across threads (#211).

``warnings.catch_warnings`` swaps the process-wide filter list and
``showwarning`` hook (up to Python 3.13, and by default in 3.14), so two
analyses recording at the same time catch each other's warnings and can
leave the filters changed. Here the recorder is a ``ContextVar``, which each
thread (and asyncio task) has its own value of:

* :func:`warn`, a drop-in for ``warnings.warn``, appends straight to the
  recorder of the calling context and touches nothing process-wide. Library
  code that can run inside an analysis should use it.
* Anything else that warns while a context records (SciPy, NumPy, user code,
  library code calling ``warnings.warn``) is picked up by a filter and a
  ``showwarning`` hook that act only on warnings issued in a recording
  context; every other thread keeps its own filters. These two are
  process-wide, so another thread's overlapping ``catch_warnings`` can still
  hide a warning of this second kind from the recorder.
"""

from __future__ import annotations

import sys
import threading
import warnings
from contextlib import contextmanager
from contextvars import ContextVar
from typing import Callable, Iterator, List, Optional, Tuple, Type

# The list the current context records into; None outside ``record_warnings``.
_RECORDER: ContextVar[Optional[List[warnings.WarningMessage]]] = ContextVar(
    "bvidfe_warning_recorder", default=None
)
# (categories to show once, those already shown), see ``once_per_category``.
_ONCE: ContextVar[Optional[Tuple[Tuple[Type[Warning], ...], set]]] = ContextVar(
    "bvidfe_warning_once", default=None
)


class _RecordingContext(type):
    def __subclasscheck__(cls, category: type) -> bool:
        return _RECORDER.get() is not None


class _IssuedWhileRecording(Warning, metaclass=_RecordingContext):
    """Filter category that every warning issued in a recording context
    belongs to, and no other: a filter applies when ``issubclass(category,
    <filter category>)``."""


_FILTER = ("always", None, _IssuedWhileRecording, None, 0)

_lock = threading.Lock()
_n_recording = 0
_hook: Optional[Callable[..., None]] = None
_hooked: Optional[Callable[..., None]] = None  # what _hook replaced
_filter_lists: List[list] = []  # every list _FILTER was put in


def _make_hook(outer: Callable[..., None]) -> Callable[..., None]:
    def _show(message, category, filename, lineno, file=None, line=None):
        recorder = _RECORDER.get()
        if recorder is None:
            outer(message, category, filename, lineno, file, line)
        else:
            recorder.append(
                warnings.WarningMessage(message, category, filename, lineno, file, line)
            )

    _show._bvidfe_outer = outer  # type: ignore[attr-defined]
    return _show


def _install() -> None:
    global _n_recording, _hook, _hooked
    with _lock:
        _n_recording += 1
        if _hook is None or warnings.showwarning is not _hook:
            # A catch_warnings block of another thread that began during a run
            # and ended after it put that run's hook back. It passes
            # everything on; drop it here instead of wrapping it.
            _hooked = warnings.showwarning
            while hasattr(_hooked, "_bvidfe_outer"):
                _hooked = _hooked._bvidfe_outer
            _hook = warnings.showwarning = _make_hook(_hooked)
        # Puts _FILTER first (once), and makes Python forget which locations
        # already warned, so a repeat of an earlier warning is recorded too.
        warnings.simplefilter("always", _IssuedWhileRecording)
        if not any(f is warnings.filters for f in _filter_lists):
            _filter_lists.append(warnings.filters)  # type: ignore[arg-type]


def _uninstall() -> None:
    global _n_recording, _hook, _hooked
    with _lock:
        _n_recording -= 1
        if _n_recording:
            return
        if _hooked is not None and warnings.showwarning is _hook:
            warnings.showwarning = _hooked
        _hook = _hooked = None
        for filters in _filter_lists:
            while _FILTER in filters:
                filters.remove(_FILTER)
        _filter_lists.clear()


@contextmanager
def record_warnings() -> Iterator[List[warnings.WarningMessage]]:
    """Record every warning issued in this context, whatever the filters,
    instead of showing it; yields the list. Other threads are unaffected.
    Pass the list to :func:`reemit` afterwards to apply the caller's
    filters."""
    if getattr(sys.flags, "context_aware_warnings", False):
        # Python >= 3.14 with catch_warnings local to the context.
        with warnings.catch_warnings(record=True) as log:
            warnings.simplefilter("always")
            token = _RECORDER.set(log)
            try:
                yield log
            finally:
                _RECORDER.reset(token)
        return
    caught: List[warnings.WarningMessage] = []
    token = _RECORDER.set(caught)
    _install()
    try:
        yield caught
    finally:
        _uninstall()
        _RECORDER.reset(token)


def warn(message: str, category: Type[Warning] = UserWarning, stacklevel: int = 1) -> None:
    """``warnings.warn``, or an entry in the recorder of a recording context
    (with the same category, file and line)."""
    recorder = _RECORDER.get()
    if recorder is None:
        if not _repeated(category):
            warnings.warn(message, category, stacklevel=stacklevel + 1)
            _mark_shown(category)
        return
    try:
        frame = sys._getframe(stacklevel)
        filename, lineno = frame.f_code.co_filename, frame.f_lineno
    except ValueError:  # deeper than the stack, as warnings.warn reports it
        filename, lineno = "sys", 1
    recorder.append(warnings.WarningMessage(category(message), category, filename, lineno))


def reemit(caught: List[warnings.WarningMessage]) -> None:
    """Issue recorded warnings again under the filters now in force, with
    their original category and location. The registry is this call's own, so
    the ``"default"`` action (once per location) drops the repeats within one
    recording, and each recording shows its own."""
    registry: dict = {}
    for w in caught:
        if not _repeated(w.category):
            warnings.warn_explicit(
                w.message, w.category, w.filename, w.lineno, registry=registry, source=w.source
            )
            _mark_shown(w.category)


@contextmanager
def once_per_category(*categories: Type[Warning]) -> Iterator[None]:
    """Within this context, :func:`warn` and :func:`reemit` pass on only the
    first warning of each category derived from *categories*; the filters
    decide what happens to it. Recorders still get every warning. Under an
    ``"error"`` filter each one raises, since one that raised does not count
    as shown."""
    token = _ONCE.set((categories, set()))
    try:
        yield
    finally:
        _ONCE.reset(token)


def _repeated(category: Type[Warning]) -> bool:
    once = _ONCE.get()
    return once is not None and category in once[1]


def _mark_shown(category: Type[Warning]) -> None:
    once = _ONCE.get()
    if once is not None and issubclass(category, once[0]):
        once[1].add(category)
