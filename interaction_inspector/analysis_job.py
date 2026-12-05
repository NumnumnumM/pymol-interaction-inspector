"""Run detached contact computation while the Qt/PyMOL thread stays available.

Only the timer and signal delivery belong to Qt.  The daemon worker receives
plain molecular data, an Event and a queue; it never owns or calls a QObject.
Closing the panel requests cooperative cancellation without a QThread teardown
race or a blocking wait in the GUI thread.
"""

from queue import Empty, SimpleQueue
from threading import Event, Thread

from .qt_compat import QtCore, QtWidgets

from .bridge import compute_analysis
from .engine import AnalysisCancelled


_COMPUTE_KEYS = ("atoms", "bonds", "ids_a", "ids_b", "settings", "nonzero_scopes")


def _compute_worker(payload, cancellation, events):
    """The worker has no reference to its job, source guard or PyMOL scene."""
    try:
        result = compute_analysis(payload,
                                  progress=lambda value, stage: events.put(("progress", (value, stage))),
                                  cancel=cancellation.is_set)
        events.put(("finished", result))
    except AnalysisCancelled:
        events.put(("cancelled", None))
    except Exception as error:
        events.put(("failed", str(error) or type(error).__name__))


class AnalysisJob(QtCore.QObject):
    progress = QtCore.Signal(int, str)
    finished = QtCore.Signal(object)
    cancelled = QtCore.Signal()
    failed = QtCore.Signal(str)
    done = QtCore.Signal()

    def __init__(self, prepared, parent=None):
        super().__init__(parent)
        # These containers were detached by prepare_analysis on the PyMOL
        # thread; the engine copies its atom dictionaries before normalizing.
        # In particular, the thread never receives prepared['source_guard'].
        self._payload = {key: prepared[key] for key in _COMPUTE_KEYS}
        self._cancellation = Event()
        self._events = SimpleQueue()
        self._thread = None
        self._started = False
        self._is_running = False
        self._poll_timer = QtCore.QTimer(self)
        self._poll_timer.setInterval(40)
        self._poll_timer.timeout.connect(self._poll)
        # Use Event.set itself as the destruction callback. No Python worker
        # retains this QObject after the panel or application is destroyed.
        self.destroyed.connect(self._cancellation.set)
        if parent is not None:
            parent.destroyed.connect(self._cancellation.set)
        application = QtWidgets.QApplication.instance()
        if application is not None:
            application.aboutToQuit.connect(self._cancellation.set)

    @property
    def is_running(self):
        return self._is_running

    def start(self):
        if self._started:
            raise RuntimeError("分析任务不能重复启动。")
        self._started = self._is_running = True
        self._thread = Thread(target=_compute_worker,
                              args=(self._payload, self._cancellation, self._events),
                              name="InteractionInspectorAnalysis", daemon=True)
        try:
            self._thread.start()
        except Exception as error:
            self._is_running = False
            self._payload = None
            try:
                self.failed.emit(str(error) or type(error).__name__)
            finally:
                self.done.emit()
            return
        self._poll_timer.start()

    def cancel(self):
        """Request cancellation; completion is delivered by cancelled/done."""
        self._cancellation.set()

    def _poll(self):
        latest_progress = None
        terminal = None
        while True:
            try:
                kind, value = self._events.get_nowait()
            except Empty:
                break
            if kind == "progress":
                latest_progress = value
            else:
                terminal = (kind, value)
        if latest_progress is not None and not self._cancellation.is_set():
            self.progress.emit(*latest_progress)
        if terminal is None:
            return
        self._poll_timer.stop()
        self._is_running = False
        self._payload = None
        kind, value = terminal
        try:
            # A cancellation between computation finishing and this GUI tick
            # still suppresses publication of the completed snapshot.
            if self._cancellation.is_set() or kind == "cancelled":
                self.cancelled.emit()
            elif kind == "finished":
                self.finished.emit(value)
            else:
                self.failed.emit(value)
        finally:
            self.done.emit()
