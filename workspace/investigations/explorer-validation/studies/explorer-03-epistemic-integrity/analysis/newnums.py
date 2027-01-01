import json,re
d=lambda f:{r['id']:r for r in json.load(open(f'pages/{f}.json'))}
num=lambda t:set(re.findall(r'(?<![\w.])[−+-]?\d[\d,]*\.?\d*(?:[kMG]\b|e[−+-]?\d+)?',t))
def new(a,b):
    return [x[:130] for x in b['text'].split('\n') if num(x)-num(a['text']) and x not in a['text']]
