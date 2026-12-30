"""Deterministically package the two public logs, keeping the original records adjacent."""
from datetime import datetime
from pathlib import Path
import hashlib
import json

folder = Path(__file__).resolve().parent
sources, events = [], []


def read(name):
    data = (folder/name).read_bytes()
    rows = [json.loads(line) for line in data.splitlines()]
    sources.append(dict(file=name, sha256=hashlib.sha256(data).hexdigest(), records=len(rows)))
    return rows


def put(t, role, kind, text, **kwargs):
    events.append(dict(t=t, role=role, type=kind, text=text, **kwargs))


for item in read('events.jsonl'):
    put(item['utc'], 'assistant', 'note', item['record'])
for i, item in enumerate(read('checks.jsonl'), 1):
    call = dict(tool='python3', call_id=f'check-{i}')
    put(item['started'], 'assistant', 'tool_call', json.dumps(item['command']), **call)
    put(item['finished'], 'tool', 'tool_result', json.dumps({k: item[k] for k in
        ('stdout', 'stderr', 'exit_code', 'expected')}, ensure_ascii=False), **call)
events.sort(key=lambda e: datetime.fromisoformat(e['t'].replace('Z', '+00:00')))
with (folder/'session.jsonl').open('w') as fp:
    for seq, event in enumerate(events, 1):
        event['t'] = event['t'][:19] + 'Z'
        print(json.dumps(dict(seq=seq, **event), ensure_ascii=False), file=fp)
m = dict(format='pc-trace/1', problem='PC-627', models=['GPT-6'], harness='Codex',
         started=events[0]['t'], ended=events[-1]['t'], events=len(events),
         events_with_time=len(events), unreadable_lines=0, kind='log', complete=False,
         omitted=['Public research log and five verification runs for this follow-up only. '
                  'Raw conversations, private context and unrecorded interactions are excluded. '
                  'Parallel source logs and drafts are provided as separate files.'],
         removed={}, sources=sources)
(folder/'manifest.json').write_text(json.dumps(m, indent=2) + '\n')
