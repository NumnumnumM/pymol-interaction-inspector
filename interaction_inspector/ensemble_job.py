"""One bounded, cancellable worker for a trajectory and its final statistics.

The caller alone reads PyMOL and validates sources. The worker receives only
detached molecular data and never retains a QObject, reader or source guard.
"""
from queue import Empty, Queue, SimpleQueue
import socket
from threading import Event, Thread
import weakref

from .qt_compat import QtCore, QtWidgets

from .bridge import compute_analysis
from .engine import AnalysisCancelled
from .ensemble import compact_record, aggregate_ensemble
from .trajectory_data import sealed_prepared
from .trajectory_engine import TrajectoryChemistryCache, compute_sealed_frame
from .spatial import use_backend

_ORIGINAL_COMPUTE_ANALYSIS = compute_analysis


_FIELDS = ('atoms', 'bonds', 'ids_a', 'ids_b', 'settings', 'nonzero_scopes',
           'state', 'selection_a', 'selection_b', 'water_selection',
           'source_signature', 'signature_kind')


class _WakeEvents:
    """Plain queue/socket output; the calculation thread holds no Qt object."""
    def __init__(self, writer):
        self._queue, self._writer = SimpleQueue(), writer

    def put(self, value):
        self._queue.put(value)
        writer = self._writer
        if writer is not None:
            try:
                writer.send(b'\0')
            except (BlockingIOError, OSError):
                # A full socket is already readable. A closed receiver means
                # its owner was destroyed or the application is shutting down.
                pass

    def get_nowait(self):
        return self._queue.get_nowait()

    def close_writer(self):
        writer, self._writer = self._writer, None
        if writer is not None:
            writer.close()


def _wakeup_sockets():
    reader, writer = socket.socketpair()
    try:
        for connection in (reader, writer):
            connection.setblocking(False)
            if connection.family in (socket.AF_INET, socket.AF_INET6):
                connection.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
        return reader, writer
    except BaseException:
        reader.close()
        writer.close()
        raise


def _worker(inputs, events, cancel, shutdown, search_backend='auto'):
    chemistry = TrajectoryChemistryCache()
    try:
        while not shutdown.is_set():
            try:
                command = inputs.get(timeout=.05)
            except Empty:
                continue
            if command[0] == 'aggregate':
                try:
                    result = aggregate_ensemble(command[1], cancelled=shutdown.is_set)
                    if not shutdown.is_set():
                        events.put(('statistics', result))
                except AnalysisCancelled:
                    pass
                except Exception as error:
                    events.put(('failed', str(error) or type(error).__name__))
                break
            _, index, payload = command
            if cancel.is_set():
                events.put(('cancelled', index))
                continue
            try:
                cancel_cb = lambda: cancel.is_set() or shutdown.is_set()
                use_fast_sealed = (compute_analysis is _ORIGINAL_COMPUTE_ANALYSIS
                                   and sealed_prepared(payload) is not None)
                with chemistry.activate(), use_backend(search_backend):
                    if use_fast_sealed:
                        computed = compute_sealed_frame(payload, chemistry, cancel=cancel_cb)
                    else:
                        computed = compute_analysis(payload, cancel=cancel_cb)
                if cancel.is_set() or shutdown.is_set():
                    raise AnalysisCancelled('该构象计算已取消。')
                record = compact_record(payload, computed, topology_cache=chemistry,
                                        copy_computed=not use_fast_sealed)
                events.put(('frame', (index, record)))
            except AnalysisCancelled:
                events.put(('cancelled', index))
            except Exception as error:
                events.put(('frame_error', (index, str(error) or type(error).__name__)))
            finally:
                payload = None
    except Exception as error:
        events.put(('failed', str(error) or type(error).__name__))
    finally:
        events.put(('done', None))
        close_writer = getattr(events, 'close_writer', None)
        if close_writer is not None:
            close_writer()


class EnsembleJob(QtCore.QObject):
    input_needed = QtCore.Signal()
    frame_finished = QtCore.Signal(int, object)
    frame_failed = QtCore.Signal(int, str)
    frame_cancelled = QtCore.Signal(int)
    frames_drained = QtCore.Signal()
    statistics_ready = QtCore.Signal(object)
    failed = QtCore.Signal(str)
    done = QtCore.Signal()

    def __init__(self, parent=None, *, search_backend='auto'):
        if type(search_backend) is not str or search_backend not in ('auto', 'grid'):
            raise ValueError('空间搜索后端须为 auto 或 grid。')
        super().__init__(parent)
        self._search_backend = search_backend
        self._inputs, self._events = Queue(2), SimpleQueue()
        self._cancel, self._shutdown = Event(), Event()
        self._native_gone = Event()
        self.destroyed.connect(self._native_gone.set)
        self._inflight, self._closed_input = 0, False
        self._drained = self._started = self._running = False
        self._poll_timer = QtCore.QTimer(self)
        self._poll_timer.setInterval(0)
        self._poll_timer.timeout.connect(self._poll)
        self._wake_reader = self._wake_notifier = self._socket_closer = None
        app_reference = None
        try:
            reader, writer = _wakeup_sockets()
            try:
                notifier = QtCore.QSocketNotifier(reader.fileno(), QtCore.QSocketNotifier.Read, self)
                notifier.activated.connect(self._ready)
            except Exception:
                reader.close()
                writer.close()
                raise
            self._events = _WakeEvents(writer)
            self._wake_reader, self._wake_notifier = reader, notifier
            # These callbacks retain only ordinary sockets/queues, and are
            # safe even while the QObject and its notifier are being deleted.
            def close_sockets():
                reader.close()
                self_events.close_writer()
                app = app_reference() if app_reference is not None else None
                if app is not None:
                    try:
                        app.aboutToQuit.disconnect(close_sockets)
                    except (TypeError, RuntimeError):
                        pass
            self_events = self._events
            self._socket_closer = close_sockets
            self.destroyed.connect(close_sockets)
        except (OSError, RuntimeError, AttributeError, TypeError):
            # Some embedded hosts cannot register socket notifiers. Preserve
            # the existing one-millisecond timer as a complete fallback.
            pass
        self.destroyed.connect(self._shutdown.set)
        self.destroyed.connect(self._cancel.set)
        if parent is not None:
            parent.destroyed.connect(self._shutdown.set)
            parent.destroyed.connect(self._cancel.set)
        app = QtWidgets.QApplication.instance()
        if app is not None:
            app.aboutToQuit.connect(self._shutdown.set)
            app.aboutToQuit.connect(self._cancel.set)
            if self._wake_reader is not None:
                app_reference = weakref.ref(app)
                app.aboutToQuit.connect(close_sockets)

    @property
    def is_running(self):
        return self._running

    @property
    def can_submit(self):
        return self._running and not self._closed_input and not self._cancel.is_set() and self._inflight < 2

    def start(self):
        if self._started:
            raise RuntimeError('构象任务不能重复启动。')
        self._started = self._running = True
        thread = Thread(target=_worker, args=(self._inputs, self._events, self._cancel, self._shutdown,
                                           self._search_backend),
                        name='InteractionInspectorTrajectory', daemon=True)
        try:
            thread.start()
        except Exception:
            self._running = False
            self._close_wakeup()
            raise
        self._poll_timer.start()

    def submit(self, index, prepared):
        if not self.can_submit:
            return False
        payload = {key: prepared.get(key) for key in _FIELDS}
        self._inputs.put_nowait(('frame', index, payload))
        self._inflight += 1
        return True

    def finish_input(self):
        self._closed_input = True
        self._kick()

    def cancel(self):
        self._cancel.set()
        self._closed_input = True
        self._kick()

    def close(self):
        self.cancel()
        self._shutdown.set()
        if not self._started:
            self._close_wakeup()

    def aggregate(self, records):
        if not self._running or self._inflight:
            raise RuntimeError('尚有未完成的构象。')
        self._inputs.put_nowait(('aggregate', records))

    def _kick(self):
        if self._running and not self._native_gone.is_set():
            try:
                self._poll_timer.start(0)
            except RuntimeError:
                # Existing owners may still close the Python wrapper after
                # its parent has deleted the native timer/notifier children.
                pass

    def _ready(self, *_arguments):
        reader = self._wake_reader
        if reader is None:
            return
        disconnected = False
        while True:
            try:
                if not reader.recv(4096):
                    disconnected = True
                    break
            except BlockingIOError:
                break
            except OSError:
                disconnected = True
                break
        self._poll()
        if (disconnected and self._running and not self._native_gone.is_set()
                and self._wake_reader is not None):
            self._close_wakeup()
            self._poll_timer.start(1)

    def _close_wakeup(self):
        if self._wake_notifier is not None:
            try:
                self._wake_notifier.setEnabled(False)
            except RuntimeError:
                pass
            self._wake_notifier = None
        reader, self._wake_reader = self._wake_reader, None
        if reader is not None:
            self._socket_closer()

    def _poll(self):
        if self._native_gone.is_set():
            self._running = False
            return
        terminal = False
        # Bounded snapshots mean at most a handful of frame events wait here.
        while True:
            try:
                kind, value = self._events.get_nowait()
            except Empty:
                break
            if kind in ('frame', 'frame_error', 'cancelled'):
                self._inflight -= 1
                if kind == 'frame':
                    self.frame_finished.emit(*value)
                elif kind == 'frame_error':
                    self.frame_failed.emit(*value)
                else:
                    self.frame_cancelled.emit(value)
            elif kind == 'statistics':
                self.statistics_ready.emit(value)
            elif kind == 'failed':
                self.failed.emit(value)
            elif kind == 'done':
                terminal = True
            if self._native_gone.is_set():
                self._running = False
                return
        if terminal:
            self._running = False
            self._poll_timer.stop()
            self._close_wakeup()
            self.done.emit()
            return
        if self._closed_input and not self._inflight and not self._drained:
            self._drained = True
            self.frames_drained.emit()
            if self._native_gone.is_set():
                self._running = False
                return
        for _ in range(2):
            if not self.can_submit:
                break
            before = self._inflight
            self.input_needed.emit()
            if self._native_gone.is_set():
                self._running = False
                return
            if self._inflight == before:
                break
        if self._wake_reader is None:
            self._poll_timer.setInterval(0 if self.can_submit else 1)
        elif self.can_submit or (self._closed_input and not self._inflight and not self._drained):
            self._poll_timer.start(0)
        else:
            self._poll_timer.stop()
