"""Shared table and correspondence-status UI helpers for ligand comparison views."""

from .qt_compat import QtWidgets


_STATES = {
    'same': '可比较',
    'mutation': '突变',
    'variant': '残基变体不同',
    'partial_scope': '原子范围不同',
    'chemistry': '化学信息不同',
    'ambiguous': '对应不唯一',
    'unsupported': '不支持',
    'missing_reference': '参考缺失',
    'missing_target': '目标缺失',
    'unmapped_chain': '链未对应',
}


def _table(headers):
    table = QtWidgets.QTableWidget(0, len(headers))
    table.setHorizontalHeaderLabels(headers)
    table.setAlternatingRowColors(True)
    table.verticalHeader().hide()
    table.verticalHeader().setMinimumSectionSize(26)
    table.verticalHeader().setDefaultSectionSize(32)
    table.setWordWrap(False)
    table.setShowGrid(False)
    table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
    table.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
    table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
    header = table.horizontalHeader()
    # The native Windows style paints unused header space white even when
    # the host palette and section QSS are dark. A locally owned Fusion
    # style respects the plugin palette without altering the host app.
    header_style = QtWidgets.QStyleFactory.create('Fusion')
    header_style.setParent(header)
    header.setStyle(header_style)
    header.setStretchLastSection(True)
    return table


def _item(text):
    item = QtWidgets.QTableWidgetItem(str(text))
    item.setToolTip(str(text))
    return item
