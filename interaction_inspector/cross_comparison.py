"""Cross-complex differences through reviewed receptor residue correspondence."""
import csv
import json
import os
from pathlib import Path
import tempfile

from .comparison import ComparisonError, contact_fingerprint, DISTANCE_DEFINITIONS
from .residue_mapping import plan_mapping
from .workspaces import workspace_title


def comparison_label(record):
    """Same readable source/ligand identity in controls, exports and filenames."""
    if record.get('label'):return record['label']
    labels=record.get('target_labels')
    if (record.get('project_origin') and isinstance(labels,(list,tuple))
            and len(labels)==2 and all(isinstance(value,str) for value in labels)):
        return ' ↔ '.join(labels)
    return workspace_title(record)


def comparison_blocker(reference,target):
    """One explanation shared by the comparison engine and review controls."""
    if any(record.get('status','complete') != 'complete' for record in (reference,target)):
        return '请选择两项已完成的分析结果。'
    if reference.get('parameters') != target.get('parameters'):
        return '分析参数不同，不能把规则变化解释为配体差异；请用相同参数重新分析。'
    versions=[record.get('rules_version') for record in (reference,target)]
    if any(not isinstance(version,str) or not version.strip()
           or version.strip().lower()=='unknown' for version in versions):
        return '分析规则版本未知，不能确认接触判据一致；请用相同规则重新分析。'
    if reference.get('rules_version') != target.get('rules_version'):
        return '分析规则版本不同，不能直接比较。'
    return ''


def build_cross_comparison(reference, target, chain_map=None, mapping=None):
    blocker=comparison_blocker(reference,target)
    if blocker:raise ComparisonError(blocker)
    # Never trust a serialized caller-provided mapping without recomputation.
    if mapping is not None:
        chain_map = {tuple(c['reference_chain']):tuple(c['target_chain']) for c in mapping.get('chains',())
                     if c.get('target_chain') is not None}
    mapping = plan_mapping(reference,target,chain_map)
    if not mapping['usable_pairs']:
        reasons='、'.join('{} {}'.format(key,count) for key,count in mapping['status_counts'].items())
        raise ComparisonError('没有可比较的受体残基对应（{}）。请在残基对应明细中核对链、化学角色、缺失和原子范围。'.format(reasons))
    rg,tg=contact_fingerprint(reference),contact_fingerprint(target)
    rp = {tuple(p['reference_residue']):p for p in mapping['pairs'] if p['status']!='ambiguous'}
    tp = {tuple(p['target_residue']):p for p in mapping['pairs'] if p['status']!='ambiguous'}
    missing_r={tuple(p['reference_residue']):p['reason'] for p in mapping['missing'] if p['reference_residue']}
    missing_t={tuple(p['target_residue']):p['reason'] for p in mapping['missing'] if p['target_residue']}
    features,seen=[],set()
    def feature(rkey,tkey,change,reason):
        a,b=rg.get(rkey,{}),tg.get(tkey,{})
        source=rkey or tkey
        return dict(reference_residue=list(rkey[:5]) if rkey else None,
            target_residue=list(tkey[:5]) if tkey else None,type=source[-2],status=source[-1],
            change=change,reason=reason,reference_rows=list(a.get('rows',())),target_rows=list(b.get('rows',())),
            reference_count=a.get('count',0),target_count=b.get('count',0),
            reference_distance=a.get('nearest_distance'),target_distance=b.get('nearest_distance'),
            distance_definition=DISTANCE_DEFINITIONS.get(source[-2],''))
    for rkey in sorted(rg):
        pair=rp.get(rkey[:5]); tkey=tuple(pair['target_residue'])+rkey[-2:] if pair else None
        if pair and pair['status']=='same':
            change,reason=('shared','') if tkey in tg else ('lost','')
        else:
            change,reason='unavailable',(pair['reason'] if pair else missing_r.get(rkey[:5],'该参考位点未建立唯一可比较对应。'))
        if tkey in tg:
            seen.add(tkey)
        features.append(feature(rkey,tkey,change,reason))
    for tkey in sorted(tg):
        if tkey in seen:
            continue
        pair=tp.get(tkey[:5]); rkey=tuple(pair['reference_residue'])+tkey[-2:] if pair else None
        if pair and pair['status']=='same':
            change,reason='new',''
        else:
            change,reason='unavailable',(pair['reason'] if pair else missing_t.get(tkey[:5],'该目标位点未建立唯一可比较对应。'))
        features.append(feature(rkey,tkey,change,reason))
    return dict(schema_version=1,reference_label=comparison_label(reference),
        target_label=comparison_label(target),
        parameters=reference.get('parameters'),rules_version=reference.get('rules_version'),
        mapping=mapping,features=features,
        counts={kind:sum(f['change']==kind for f in features) for kind in ('shared','new','lost','unavailable')},
        notes=['比较按受体残基、相互作用类型和证据状态统计，保留原始接触行号。',
               '配体 B 可以不同；共有 / 新增 / 丢失描述对应受体位点与各自配体的接触，并未推断两个配体的原子对应。',
               '距离与接触数量不是结合能或亲和力评分；对齐变换未应用到源结构。'])


def export_cross_comparison(comparison,path):
    """Atomic JSON/CSV export, retaining original source row numbers."""
    path=Path(path)
    if path.suffix.lower() not in ('.csv','.json'):
        raise ComparisonError('请选择 CSV 或 JSON 导出。')
    fd,name=tempfile.mkstemp(prefix='.ia-cross-',suffix='.tmp',dir=path.parent)
    try:
        with os.fdopen(fd,'w',encoding='utf-8-sig' if path.suffix.lower()=='.csv' else 'utf-8',newline='') as handle:
            if path.suffix.lower()=='.json':
                json.dump(comparison,handle,ensure_ascii=False,indent=2,allow_nan=False)
            else:
                fields=['reference_label','target_label','change','reference_residue','target_residue','reference_chain','target_chain','type','status',
                        'reference_count','target_count','reference_distance_A','target_distance_A','distance_definition',
                        'reference_rows_1based','target_rows_1based','reference_object','target_object','reason']
                writer=csv.DictWriter(handle,fieldnames=fields);writer.writeheader()
                for f in comparison['features']:
                    r,t=f['reference_residue'],f['target_residue']
                    writer.writerow(dict(reference_label=comparison['reference_label'],target_label=comparison['target_label'],
                        change=f['change'],reference_residue='{} {}'.format(r[4],r[3]) if r else '',
                        target_residue='{} {}'.format(t[4],t[3]) if t else '',reference_chain=r[2] if r else '',target_chain=t[2] if t else '',
                        type=f['type'],status=f['status'],reference_count=f['reference_count'],target_count=f['target_count'],
                        reference_distance_A=f['reference_distance'],target_distance_A=f['target_distance'],distance_definition=f['distance_definition'],
                        reference_rows_1based=';'.join(str(i+1) for i in f['reference_rows']),target_rows_1based=';'.join(str(i+1) for i in f['target_rows']),
                        reference_object=r[0] if r else '',target_object=t[0] if t else '',reason=f['reason']))
        os.replace(name,path)
    finally:
        if os.path.exists(name):os.unlink(name)
    return str(path)
