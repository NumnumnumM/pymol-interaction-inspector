"""Latest-request-only detached layout jobs. Qt painting stays on its thread."""
from copy import deepcopy
from queue import SimpleQueue, Empty
from threading import Thread
from pymol.Qt import QtCore


class LayoutJob(QtCore.QObject):
    finished=QtCore.Signal(object,object)
    failed=QtCore.Signal(object,str)
    busy_changed=QtCore.Signal(bool)

    def __init__(self,parent=None):
        super().__init__(parent)
        self._generation=0
        self._running=False
        self._pending=None
        self._queue=SimpleQueue()
        self._timer=QtCore.QTimer(self)
        self._timer.setInterval(30)
        self._timer.timeout.connect(self._poll)

    @property
    def busy(self):
        return self._running or self._pending is not None

    def request(self,key,compute):
        self._generation+=1
        self._pending=(self._generation,key,compute)
        self.busy_changed.emit(True)
        if not self._running:
            self._start()

    def cancel(self):
        self._generation+=1
        self._pending=None
        self.busy_changed.emit(False)

    def _start(self):
        if self._pending is None:
            return
        generation,key,compute=self._pending
        self._pending=None; self._running=True
        queue=self._queue
        def work():
            try: queue.put((generation,key,compute(),None))
            except Exception as error: queue.put((generation,key,None,str(error) or type(error).__name__))
        Thread(target=work,name='InteractionInspectorLayout',daemon=True).start()
        self._timer.start()

    def _poll(self):
        try: generation,key,value,error=self._queue.get_nowait()
        except Empty: return
        self._running=False; self._timer.stop()
        if generation==self._generation:
            if error: self.failed.emit(key,error)
            else: self.finished.emit(key,value)
        if self._pending is not None: self._start()
        elif not self._running: self.busy_changed.emit(False)
