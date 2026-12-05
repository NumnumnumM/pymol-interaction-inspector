"""Reviewable, source-linked comparison of independently loaded complexes."""
import re

from .qt_compat import QtCore, QtGui, QtWidgets

from .comparison import ComparisonError
from .cross_comparison import build_cross_comparison, export_cross_comparison, comparison_blocker, comparison_label
from .residue_mapping import plan_mapping, residue_label
from .theme import PANEL_STYLE, PluginTheme, host_background
from .controls import install_control_style, TargetComboBox
from .fluent import install_fluent

_CHANGES={'shared':'共有','new':'新增','lost':'丢失','unavailable':'不可比较 / NA'}
_TYPES={'hbond':'氢键','hydrophobic':'疏水','salt_bridge':'盐桥','pi_stacking':'π–π',
        'cation_pi':'阳离子–π','water_bridge':'水桥','halogen_bond':'卤键','metal_coordination':'金属配位'}
_STATES={'same':'可比较','mutation':'突变','variant':'残基变体不同','partial_scope':'原子范围不同',
         'chemistry':'化学信息不同',
         'ambiguous':'对应不唯一','unsupported':'不支持','missing_reference':'参考缺失',
         'missing_target':'目标缺失','unmapped_chain':'链未对应'}


def _table(headers):
    table=QtWidgets.QTableWidget(0,len(headers));table.setHorizontalHeaderLabels(headers)
    table.setAlternatingRowColors(True);table.verticalHeader().hide()
    table.verticalHeader().setMinimumSectionSize(26);table.verticalHeader().setDefaultSectionSize(32)
    table.setWordWrap(False);table.setShowGrid(False)
    table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
    table.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
    table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
    header=table.horizontalHeader()
    # The native Windows style paints unused header space white even when
    # the host palette and section QSS are dark. A locally owned Fusion
    # style respects the plugin palette without altering the host app.
    header_style=QtWidgets.QStyleFactory.create('Fusion')
    header_style.setParent(header);header.setStyle(header_style)
    header.setStretchLastSection(True)
    return table


def _item(text):
    item=QtWidgets.QTableWidgetItem(str(text));item.setToolTip(str(text));return item


class CrossComparisonDialog(QtWidgets.QDialog):
    contact_requested=QtCore.Signal(object)

    def __init__(self,parent=None,records=(),theme=None):
        super().__init__(parent)
        self.setObjectName('iiSettings');self.setWindowTitle('同受体配体接触对比')
        self.setModal(False);self.resize(1100,780);self.setMinimumSize(720,540)
        self.records=[];self.mapping=None;self.comparison=None;self._building=False;self._shown=[]
        layout=QtWidgets.QVBoxLayout(self);layout.setContentsMargins(18,18,18,18);layout.setSpacing(10)
        self.intro=QtWidgets.QLabel('① 分别完成两个复合物的分析并保留体系　② 选择参考与对比体系　③ 核对受体链并确认比较。\n受体 A 按序列位点对应，配体 B 可以不同；无需先合并或叠合结构。')
        self.intro.setWordWrap(True);layout.addWidget(self.intro)
        bar=QtWidgets.QHBoxLayout()
        bar.addWidget(QtWidgets.QLabel('参考体系'))
        self.reference=TargetComboBox();bar.addWidget(self.reference,1)
        bar.addWidget(QtWidgets.QLabel('对比体系'))
        self.target=TargetComboBox();bar.addWidget(self.target,1)
        self.auto_button=QtWidgets.QPushButton('重新建议对应');bar.addWidget(self.auto_button)
        layout.addLayout(bar)
        self.mapping_table=_table(['参考受体链','对应目标链（可手动指定）','一致性 / 双侧覆盖率','对应情况'])
        self.mapping_table.setMinimumHeight(76);self.mapping_table.setMaximumHeight(190)
        layout.addWidget(self.mapping_table)
        review=QtWidgets.QHBoxLayout()
        self.mapping_status=QtWidgets.QLabel('请选择两个已分析的体系。');self.mapping_status.setWordWrap(True)
        review.addWidget(self.mapping_status,1)
        self.compare_button=QtWidgets.QPushButton('确认对应并比较');self.compare_button.setObjectName('iiRun')
        review.addWidget(self.compare_button);layout.addLayout(review)
        self.tabs=QtWidgets.QTabWidget();layout.addWidget(self.tabs,1)
        page=QtWidgets.QWidget();pv=QtWidgets.QVBoxLayout(page);pv.setContentsMargins(0,8,0,0)
        fl=QtWidgets.QHBoxLayout();self.summary=QtWidgets.QLabel('尚未比较');fl.addWidget(self.summary,1)
        self.filter=TargetComboBox();self.filter.addItem('全部接触',None)
        for key,value in _CHANGES.items():self.filter.addItem(value,key)
        fl.addWidget(self.filter);pv.addLayout(fl)
        self.differences=_table(['变化','参考残基','对比残基','类型 / 证据','参考条数','对比条数','距离 参考 / 对比（Å）','说明'])
        pv.addWidget(self.differences,1);self.tabs.addTab(page,'接触差异')
        self.residues=_table(['参考残基','目标残基','对应状态','说明']);self.tabs.addTab(self.residues,'残基对应明细')
        self.notes=QtWidgets.QLabel();self.notes.setWordWrap(True);self.notes.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        notes_page=QtWidgets.QScrollArea();notes_page.setWidgetResizable(True);notes_page.setWidget(self.notes)
        self.tabs.addTab(notes_page,'拟合与解释')
        bottom=QtWidgets.QHBoxLayout()
        self.locate_reference=QtWidgets.QPushButton('定位参考接触');self.locate_target=QtWidgets.QPushButton('定位目标接触')
        bottom.addWidget(self.locate_reference);bottom.addWidget(self.locate_target);bottom.addStretch(1)
        self.csv_button=QtWidgets.QPushButton('导出 CSV');self.json_button=QtWidgets.QPushButton('导出 JSON')
        bottom.addWidget(self.csv_button);bottom.addWidget(self.json_button)
        self.close_button=QtWidgets.QPushButton('关闭');bottom.addWidget(self.close_button);layout.addLayout(bottom)
        self.reference.currentIndexChanged.connect(self._suggest)
        self.target.currentIndexChanged.connect(self._suggest)
        self.auto_button.clicked.connect(self._suggest)
        self.compare_button.clicked.connect(self.compare)
        self.filter.currentIndexChanged.connect(self._fill_features)
        self.differences.itemSelectionChanged.connect(self._update_buttons)
        self.differences.itemDoubleClicked.connect(lambda *_:self._locate('target'))
        self.locate_reference.clicked.connect(lambda:self._locate('reference'))
        self.locate_target.clicked.connect(lambda:self._locate('target'))
        self.csv_button.clicked.connect(lambda:self._export('csv'));self.json_button.clicked.connect(lambda:self._export('json'))
        self.close_button.clicked.connect(self.close)
        install_control_style(self);install_fluent(self)
        self.set_theme(theme or PluginTheme(host_background()))
        self.set_records(records)
        from .i18n import install_live_i18n
        install_live_i18n(self)

    @staticmethod
    def _label(record):
        return comparison_label(record)

    def set_theme(self,theme):
        self.theme=theme;self.setPalette(theme.palette(self.palette()))
        self.setStyleSheet(PANEL_STYLE.substitute(theme.values)+
            'QHeaderView {background:'+theme.values['raised']+';}')
        for table in (self.mapping_table,self.differences,self.residues):
            table.setPalette(theme.palette(table.palette()))
            header=table.horizontalHeader();palette=theme.palette(header.palette())
            for role in (QtGui.QPalette.Window,QtGui.QPalette.Base):
                palette.setColor(role,QtGui.QColor(theme.values['raised']))
            header.setPalette(palette);header.viewport().setPalette(palette)
            header.viewport().setAutoFillBackground(True)

    def set_records(self,records):
        records=list(records)
        if records and isinstance(records[0],dict) and 'result' in records[0]:
            records=[r['result'] for r in records]
        previous=[self.reference.currentData(),self.target.currentData()]
        self._building=True;self.records=records
        for box in (self.reference,self.target):
            box.clear()
            for index,record in enumerate(records):box.addItem(self._label(record),index)
        self.reference.setCurrentIndex(previous[0] if isinstance(previous[0],int) and previous[0]<len(records) else 0)
        self.target.setCurrentIndex(previous[1] if isinstance(previous[1],int) and previous[1]<len(records) else min(1,len(records)-1))
        self._building=False;self._suggest()

    def _pair(self):
        if len(self.records)<2:
            raise ComparisonError('请先在主界面分别分析两个复合物并保留体系，再打开此窗口；仅加载第二个结构不会创建分析记录。')
        a,b=self.reference.currentData(),self.target.currentData()
        if a is None or b is None or a==b:raise ComparisonError('请选择两个不同的已完成分析体系。')
        return self.records[a],self.records[b]

    def _clear_comparison(self):
        self.comparison=None;self._shown=[];self.differences.setRowCount(0)
        self.summary.setText('对应或体系已变更，请确认后比较。');self._update_buttons()

    def _suggest(self,*_):
        if self._building:return
        self._clear_comparison();self.mapping=None;self.mapping_table.setRowCount(0)
        self.residues.setRowCount(0);self.notes.clear()
        try:
            reference,target=self._pair();proposal=plan_mapping(reference,target)
            self._building=True
            self.mapping_table.setRowCount(len(proposal['reference_chains']))
            suggested={tuple(c['reference_chain']):c.get('target_chain') for c in proposal['chains']}
            for row,chain in enumerate(proposal['reference_chains']):
                key=tuple(chain['key']);self.mapping_table.setItem(row,0,_item(chain['label']))
                box=TargetComboBox();box.addItem('未指定 / 不比较',None)
                for target_chain in proposal['target_chains']:box.addItem(target_chain['label'],tuple(target_chain['key']))
                target_key=suggested.get(key)
                if target_key is not None:
                    # Qt compares arbitrary Python QVariant payloads by object
                    # identity in findData; chain tuples need value equality.
                    box.setCurrentIndex(next((i for i in range(1,box.count())
                        if tuple(box.itemData(i))==tuple(target_key)),0))
                box.setProperty('reference_chain',key)
                suggestion=next(c for c in proposal['chains'] if tuple(c['reference_chain'])==key)
                box.setToolTip(suggestion.get('reason') or '可以核对后手动更改目标链。')
                box.currentIndexChanged.connect(self._review)
                self.mapping_table.setCellWidget(row,1,box)
                self.mapping_table.setRowHeight(row,40)
            self.mapping_table.setFixedHeight(min(190,max(76,
                self.mapping_table.horizontalHeader().height()+min(3,self.mapping_table.rowCount())*40+8)))
            self._building=False;self._review()
        except (ComparisonError,KeyError,TypeError,ValueError) as error:
            self._building=False;self.mapping_status.setText(str(error));self.compare_button.setEnabled(False)

    def _chain_map(self):
        return {tuple(self.mapping_table.cellWidget(row,1).property('reference_chain')):
                tuple(self.mapping_table.cellWidget(row,1).currentData())
                for row in range(self.mapping_table.rowCount())
                if self.mapping_table.cellWidget(row,1).currentData() is not None}

    def _review(self,*_):
        if self._building:return
        self._clear_comparison();self.mapping=None
        try:
            reference,target=self._pair();mapping=plan_mapping(reference,target,self._chain_map())
            self.mapping=mapping
            for row,chain in enumerate(mapping['chains']):
                if chain.get('target_chain') is None:
                    score='未对应';detail=chain['reason']
                else:
                    score='{:.1%} / {:.1%} · {:.1%}'.format(chain['identity'],chain['reference_coverage'],chain['target_coverage'])
                    detail='可比 {} · 化学角色/连接不同 {} · 原子范围不同 {} · 突变 {} · 歧义 {} · 缺失 {} / {}'.format(
                        chain['usable'],chain['chemistry'],chain['partial_scope'],chain['mutations'],chain['ambiguous'],chain['missing_reference'],chain['missing_target'])
                self.mapping_table.setItem(row,2,_item(score));self.mapping_table.setItem(row,3,_item(detail))
            rows=mapping['pairs']+mapping['missing'];self.residues.setRowCount(len(rows))
            for row,item in enumerate(rows):
                values=[residue_label(item['reference_residue']) if item['reference_residue'] else '—',
                    residue_label(item['target_residue']) if item['target_residue'] else '—',_STATES.get(item['status'],item['status']),item['reason']]
                for col,value in enumerate(values):self.residues.setItem(row,col,_item(value))
            fit=mapping['fit']
            fit_text='CA 拟合：{} 个对应原子，RMSD {:.3f} Å。'.format(fit['count'],fit['rmsd']) if fit['available'] else fit['reason']
            self.notes.setText('\n\n'.join([fit_text]+mapping['notes']+[
                '空间变换仅由对应 CA 计算并随 JSON 导出，未应用到原始分子。定位按钮仍使用各体系的原始坐标。',
                '共有 / 新增 / 丢失仅针对相同残基、同一所选重原子范围和相同判据。突变、缺失、歧义和范围不一致的接触标记 NA。',
                '两侧配体 B 可以完全不同。比较的是同一受体位点与各自配体的接触，不要求配体具有相同原子、名称或结构。',
                '满足判据与候选分别比较；接触数量和几何变化不代表结合能或亲和力。']))
            blocker=comparison_blocker(reference,target)
            excluded=' · '.join('{} {}'.format(_STATES.get(status,status),count)
                for status,count in mapping['status_counts'].items() if status!='same')
            status='{} 对残基可比较{}。{}'.format(mapping['usable_pairs'],
                '；NA：'+excluded if excluded else '',fit_text)
            if blocker:status+='\n'+blocker
            elif not mapping['usable_pairs']:
                status+='\n没有可比较的受体位点；请核对链选择，并查看“残基对应明细”中的具体原因。'
            elif mapping['representation_differences']:
                status+='\n{} 个位点仅输入表示不同，实际分析角色一致；候选与满足判据仍分别统计。'.format(mapping['representation_differences'])
            self.mapping_status.setText(status)
            self.compare_button.setEnabled(bool(mapping['usable_pairs']) and not blocker)
            for table in (self.mapping_table,self.residues):table.resizeColumnsToContents()
        except (ComparisonError,KeyError,TypeError,ValueError) as error:
            self.mapping_status.setText(str(error));self.compare_button.setEnabled(False)

    def compare(self,*_):
        try:
            reference,target=self._pair()
            self.comparison=build_cross_comparison(reference,target,self._chain_map())
            self._fill_features();self.tabs.setCurrentIndex(0)
        except (ComparisonError,KeyError,TypeError,ValueError) as error:
            self._clear_comparison();self.mapping_status.setText(str(error))

    def _fill_features(self,*_):
        if not self.comparison:return
        wanted=self.filter.currentData()
        self._shown=[f for f in self.comparison['features'] if wanted is None or f['change']==wanted]
        self.differences.setRowCount(len(self._shown))
        counts=self.comparison['counts']
        self.summary.setText('共有 {shared} · 新增 {new} · 丢失 {lost} · NA {unavailable}'.format(**counts))
        for row,f in enumerate(self._shown):
            distance=lambda x:'—' if x is None else '{:.2f}'.format(x)
            values=[_CHANGES[f['change']],residue_label(f['reference_residue']) if f['reference_residue'] else '—',
                residue_label(f['target_residue']) if f['target_residue'] else '—',
                '{} / {}'.format(_TYPES.get(f['type'],f['type']),'候选' if f['status']=='candidate' else '满足判据'),
                f['reference_count'],f['target_count'],'{} / {}'.format(distance(f['reference_distance']),distance(f['target_distance'])),f['reason']]
            for col,value in enumerate(values):self.differences.setItem(row,col,_item(value))
        self.differences.resizeColumnsToContents();self._update_buttons()

    def _update_buttons(self):
        row=self.differences.currentRow();feature=self._shown[row] if 0<=row<len(self._shown) else None
        self.locate_reference.setEnabled(bool(feature and feature['reference_rows']))
        self.locate_target.setEnabled(bool(feature and feature['target_rows']))
        self.csv_button.setEnabled(self.comparison is not None);self.json_button.setEnabled(self.comparison is not None)

    def _locate(self,side):
        row=self.differences.currentRow()
        if not 0<=row<len(self._shown):return
        indices=self._shown[row][side+'_rows']
        if not indices:return
        reference,target=self._pair()
        self.contact_requested.emit(dict(result=reference if side=='reference' else target,contact_index=indices[0]))

    def _export(self,extension):
        if self.comparison is None:return
        from .i18n import tr
        stem=re.sub(r'[^\w.\-]+','_',self.comparison['reference_label']+'_'+self.comparison['target_label'])+'_接触差异'
        path,_=QtWidgets.QFileDialog.getSaveFileName(self,tr('导出同受体配体接触对比'),stem+'.'+extension,
                                                   extension.upper()+' (*.'+extension+')')
        if path:
            try:export_cross_comparison(self.comparison,path)
            except (OSError,ComparisonError,ValueError) as error:
                QtWidgets.QMessageBox.warning(self,tr('无法导出'),tr(str(error)))
