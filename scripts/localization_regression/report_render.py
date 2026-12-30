#!/usr/bin/env python3
"""从同一批次的校验文件、实录汇总生成 Markdown 和离线 HTML。"""
import argparse
from html import escape
import json
from pathlib import Path

HEADERS = ['用例', '首锁 s', 'P95 m', '同帧 ΔP95 m', '最大误差 m', '停车最大偏移 m',
           '门洞', '室内', '离域误锁', '返场重获 s', '结论']


def number(x, digits=4):
    return '—' if x is None else f'{x:.{digits}f}'


def metrics(case):
    current = case.get('candidate', {})
    accuracy = current.get('accuracy', {})
    pair = case.get('paired', {})
    old, new = (pair.get(k, {}).get('p95_m') for k in ('baseline', 'candidate'))
    delta = '—' if None in (old, new) else f'{new-old:+.4f}'
    stops = [s['excursion_m'] for s in current.get('stops', []) if s['excursion_m'] is not None]
    recovery = current.get('reentry', {})

    def matched(key):
        counts = current.get(key, {})
        return f"{counts['accepted']}/{counts['frames']}" if counts.get('frames') else '—'

    return [number(current.get('first_lock_s'), 2), number(accuracy.get('p95_m')), delta,
            number(accuracy.get('max_m')), number(max(stops, default=None)), matched('gates'),
            matched('indoor'), str(recovery.get('adverse_relocks', '—')), number(recovery.get('delay_s'), 2)]


def render(path, summary=None):
    m = json.loads(path.read_text(encoding='utf-8'))
    l1, l2 = m['l1'], m['l2']
    if summary is None:
        summary = path.parent / l2['summary']['path']
    result = json.loads(summary.read_text(encoding='utf-8'))
    if result.get('batch_id') != m['batch_id'] or result.get('suite_sha256') != m['suite_sha256']:
        raise ValueError('实录汇总与发版批次或套件不一致')
    cases = result['cases']
    rows = {False: [], True: []}
    details = []
    passed = 0
    for name in l2['required_cases'] + l2['diagnostic_cases']:
        diagnostic = name in l2['diagnostic_cases']
        case = cases.get(name, {})
        ok = case.get('passed') is True
        passed += int(ok and not diagnostic)
        state = ('通过' if ok else '不通过') if case else '未完成'
        rows[diagnostic].append([name, *metrics(case), state])
        if case.get('failures'):
            details.append(name + '　' + '，'.join(case['failures']))
    title = '定位发版回归 · ' + ('允许打包' if m['release_pass'] else '禁止打包')
    md = ['# ' + title, '']
    html = ['<!doctype html><html lang="zh-CN"><meta charset="utf-8">',
            '<meta name="viewport" content="width=device-width,initial-scale=1">',
            f'<title>{escape(title)}</title><style>',
            'body{font:15px/1.5 system-ui;color:#182e42;margin:2em auto;max-width:1180px;padding:0 1em}'
            'h1{font-size:1.55em}h2{font-size:1.1em;margin-bottom:.4em}p{margin:.35em 0;overflow-wrap:anywhere}'
            'div{overflow:auto}table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}'
            'th,td{white-space:nowrap;text-align:right;padding:.3em .5em;border-bottom:1px solid #ccd7e1}'
            'th{background:#eaf0f6}td:first-child,th:first-child{text-align:left}.bad{color:#a11}'
            '@media print{body{font-size:10px;margin:0}div{overflow:visible}@page{size:A4 landscape}}',
            '</style><body>', f'<h1>{escape(title)}</h1>']

    def paragraph(text):
        md.extend([text, ''])
        html.append(f'<p>{escape(text)}</p>')

    def table(label, headers, content):
        md.extend(['## ' + label, ''])
        html.extend([f'<h2>{escape(label)}</h2>', '<div><table>'])
        for i, row in enumerate([headers, *content]):
            md.append('| ' + ' | '.join(v.replace('|', r'\|') for v in row) + ' |')
            if i == 0:
                md.append('|' + '---|' * len(row))
            tag = 'td' if i else 'th'
            html.append('<tr class="bad">' if row[-1] in ('不通过', '未完成') else '<tr>')
            html.extend(f'<{tag}>{escape(v)}</{tag}>' for v in row)
            html.append('</tr>')
        md.append('')
        html.append('</table></div>')

    paragraph(f"{m['batch_id']}　{m['generated_at']}　套件 {m['suite_name']}　基线 {result.get('baseline_revision', '—')}")
    paragraph(f"L1　CTest {sum(l1['tests'].values())}/{len(l1['expected_tests'])} 通过，"
              f"混合建图 {l1['hybrid_passed']} 项通过。L2　必测 {passed}/{len(rows[False])} 通过。"
              '打包前仍需检查当前源码，打包后核对两个交付包。')
    if m.get('error') or result.get('error'):
        paragraph(m.get('error') or result['error'])
    table('源码版本', ['仓库', '完整提交 SHA', '工作区'],
          [[k, v['sha'], '干净' if v['clean'] else '有改动'] for k, v in m['repositories'].items()])
    table('必测实录', HEADERS, rows[False])
    if rows[True]:
        table('诊断对照（不计入必测结论）', HEADERS, rows[True])
    for text in details:
        paragraph(text)
    paragraph('首锁从原始录包起点计时。P95 增量使用候选和基线的共同有效帧。门洞和室内为匹配帧数/总帧数。'
              '室内不计绝对误差。离域误锁包括未验证的重定位。返场耗时从重回地图时算起。— 表示不适用或无有效值。')
    (path.parent / 'report.md').write_text('\n'.join(md), encoding='utf-8')
    (path.parent / 'report.html').write_text('\n'.join(html + ['</body></html>']), encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--summary', type=Path)
    args = parser.parse_args()
    render(args.manifest, args.summary)
