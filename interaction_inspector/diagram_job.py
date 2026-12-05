"""Latest-request-only detached layout jobs. Qt painting stays on its thread."""
from copy import deepcopy
from queue import SimpleQueue, Empty
from threading import Thread
from contextvars import ContextVar
from .qt_compat import QtCore
from .diagram_routes import responsive_layout


_STAGE_REPORTER = ContextVar('interaction_inspector_layout_stage', default=None)


def report_layout_stage(text):
    """Report a real layout phase through a plain, worker-local callback."""
    reporter = _STAGE_REPORTER.get()
    if reporter is not None:
        reporter(str(text))


class LayoutJob(QtCore.QObject):
    finished=QtCore.Signal(object,object)
    failed=QtCore.Signal(object,str)
    busy_changed=QtCore.Signal(bool)
    progress=QtCore.Signal(object,str)

    def __init__(self,parent=None,*,defer_start=False):
        super().__init__(parent)
        self._defer_start=bool(defer_start)
        self._generation=0
        self._running=False
        self._pending=None
        self._queue=SimpleQueue()
        self._timer=QtCore.QTimer(self)
        self._timer.setInterval(30)
        self._timer.timeout.connect(self._poll)
        # Return to Qt once before starting a cold CPU-heavy layout. This
        # lets the newly selected page paint its busy state first. The timer
        # is owned by this QObject, so destruction cancels the pending start.
        self._start_timer=QtCore.QTimer(self)
        self._start_timer.setSingleShot(True)
        self._start_timer.setInterval(16)
        self._start_timer.timeout.connect(self._start)

    @property
    def busy(self):
        return self._running or self._pending is not None

    def request(self,key,compute):
        self._generation+=1
        self._pending=(self._generation,key,compute)
        self.busy_changed.emit(True)
        if not self._running:
            if self._defer_start:
                if not self._start_timer.isActive():
                    self._start_timer.start()
            else:
                self._start()

    def cancel(self):
        self._generation+=1
        self._pending=None
        self._start_timer.stop()
        self.busy_changed.emit(False)

    def _start(self):
        if self._running or self._pending is None:
            return
        self._start_timer.stop()
        generation,key,compute=self._pending
        self._pending=None; self._running=True
        queue=self._queue
        def work():
            token=_STAGE_REPORTER.set(lambda text:queue.put((generation,key,text,None,'progress')))
            try:
                with responsive_layout():
                    value=compute()
                queue.put((generation,key,value,None))
            except Exception as error: queue.put((generation,key,None,str(error) or type(error).__name__))
            finally:
                _STAGE_REPORTER.reset(token)
        try:
            Thread(target=work,name='InteractionInspectorLayout',daemon=True).start()
        except Exception as error:
            self._running=False
            if generation==self._generation:
                self.failed.emit(key,str(error) or type(error).__name__)
            if self._pending is not None:
                self._start_timer.start()
            elif not self._running:
                self.busy_changed.emit(False)
            return
        self._timer.start()

    def _poll(self):
        latest=None
        terminal=None
        while True:
            try: event=self._queue.get_nowait()
            except Empty: break
            if len(event)==5 and event[4]=='progress':
                generation,key,text,_error,_kind=event
                if generation==self._generation:
                    latest=(generation,key,text)
                continue
            terminal=event
            break
        if latest is not None and latest[0]==self._generation:
            self.progress.emit(latest[1],latest[2])
        if terminal is None:
            return
        generation,key,value,error=terminal
        self._running=False; self._timer.stop()
        if generation==self._generation:
            if error: self.failed.emit(key,error)
            else: self.finished.emit(key,value)
        if self._pending is not None: self._start()
        elif not self._running: self.busy_changed.emit(False)
