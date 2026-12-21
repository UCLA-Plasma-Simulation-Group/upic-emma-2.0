"""wrap floating point literals of CUDA code in RL(), the cast to the
working precision real_t, so that single precision builds compute in
float (a bare 0.5 would promote float arithmetic to double)."""
import re, sys
LIT = re.compile(r'(?<![\w.])((?:\d+\.\d*|\.\d+)(?:[eE][+-]?\d+)?|\d+[eE][+-]?\d+)(?![\w.])')
def wrap(src):
    out = []; incom = False
    for line in src.split('\n'):
        if line.lstrip().startswith('#'):
            out.append(line); continue
        res = ''; i = 0
        while i < len(line):
            if incom:
                j = line.find('*/', i)
                if j < 0: res += line[i:]; i = len(line)
                else: res += line[i:j+2]; i = j + 2; incom = False
            else:
                j = line.find('/*', i)
                code = line[i:] if j < 0 else line[i:j]
                code = LIT.sub(lambda m: 'RL(%s)' % m.group(1), code)
                # strings are not touched: only printf formats contain dots
                res += code
                if j < 0: i = len(line)
                else: res += '/*'; i = j + 2; incom = True
        out.append(res)
    return '\n'.join(out)
if __name__ == '__main__':
    for f in sys.argv[1:]:
        s = open(f).read()
        open(f, 'w').write(wrap(s))
