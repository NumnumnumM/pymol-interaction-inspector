"""Atomic UTF-8 exports for detached scientific analyses."""
from contextlib import contextmanager
import os
from pathlib import Path
import tempfile


@contextmanager
def atomic_text(path, encoding='utf-8'):
    target = Path(path).expanduser().absolute()
    if target.suffix.lower() not in ('.csv','.json'):
        raise ValueError('请选择 .csv 或 .json 文件。')
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode='w',encoding=encoding,newline='',
                                         dir=target.parent,delete=False) as handle:
            temporary = handle.name
            yield handle
        os.replace(temporary,target)
    finally:
        if temporary and os.path.isfile(temporary):
            os.unlink(temporary)
