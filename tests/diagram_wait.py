"""Event-driven native tests wait for detached layout delivery, not fixed sleeps."""
from time import monotonic,sleep


def wait_for_diagram(application,graph,timeout=10.):
    if graph is None:
        return
    end=monotonic()+timeout
    while getattr(graph,'_layout_job_key',None) is not None:
        try:
            graph.objectName()  # A hidden tab still computes; only stop if destroyed.
        except RuntimeError:
            return
        if monotonic()>=end:
            raise AssertionError('Background diagram layout did not finish within its bounded test deadline')
        application.processEvents()
        sleep(.001)
    application.processEvents()
