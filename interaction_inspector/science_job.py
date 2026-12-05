"""Small cancellable detached calculation runner for geometry-only functions."""
from queue import Empty, SimpleQueue
from threading import Event, Thread
from .qt_compat import QtCore
from .engine import AnalysisCancelled


def _work(function, arguments, events, cancellation):
    try:
        value = function(**arguments, progress=lambda p,s: events.put(('progress',(p,s))),
                         cancel=cancellation.is_set)
        events.put(('finished', value))
    except AnalysisCancelled:
        events.put(('cancelled', None))
    except Exception as error:
        events.put(('failed', str(error)))


class ScienceJob(QtCore.QObject):
    progress = QtCore.Signal(int, str)
    finished = QtCore.Signal(object)
    failed = QtCore.Signal(str)
    cancelled = QtCore.Signal()
    done = QtCore.Signal()

    def __init__(self, function, arguments, parent=None):
        super().__init__(parent)
        self._function, self._arguments = function, arguments
        self._events, self._cancel = SimpleQueue(), Event()
        self._timer = QtCore.QTimer(self)
        self._timer.setInterval(40)
        self._timer.timeout.connect(self._poll)
        self._started = False
        self.destroyed.connect(self._cancel.set)
        if parent is not None:
            parent.destroyed.connect(self._cancel.set)

    def start(self):
        if self._started:
            raise RuntimeError('计算任务不能重复启动。')
        self._started = True
        thread = Thread(target=_work, args=(self._function, self._arguments, self._events, self._cancel),
                        name='InteractionInspectorGeometry', daemon=True)
        try:
            thread.start()
        except Exception as error:
            self.failed.emit(str(error))
            self.done.emit()
            return
        self._timer.start()

    def cancel(self):
        self._cancel.set()

    def _poll(self):
        last = None
        while True:
            try:
                kind, value = self._events.get_nowait()
            except Empty:
                break
            if kind == 'progress':
                last = value
                continue
            self._timer.stop()
            if self._cancel.is_set() or kind == 'cancelled':
                self.cancelled.emit()
            elif kind == 'finished':
                self.finished.emit(value)
            else:
                self.failed.emit(value)
            self.done.emit()
            return
        if last and not self._cancel.is_set():
            self.progress.emit(*last)
