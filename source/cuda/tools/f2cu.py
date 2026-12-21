#!/usr/bin/env python3
"""
f2cu.py : translate the Fourier-space field routines of UPIC-EMMA
(source/f77/libmpfield2.f, libmpfieldpml2.f) into CUDA kernels for the
GPU branch.

The routines share one structure (V. K. Decyk's MPP* field solvers):

      <scalar setup>
      if (kstrt.gt.nxh) go to NN | return
      do 20 j = 1, kxps
         <per-column setup>
         if ((j+joff).gt.0) then
            do 10 k = 2, nyh
               <body for rows k and k1 = ny2-k>
         10 continue
            <tail for rows 1 and nyh+1 of column j>
         endif
         <per-column epilogue, energy sums>
      20 continue
      if (ks.eq.0) then
         <setup>
         do 30 k = 2, nyh
            <body for rows k and k1 of column 1 (kx = 0 and nx/2)>
      30 continue
         <tail for rows 1 and nyh+1 of column 1>
      endif
      <final energies>

The generated kernel runs one block per column j; threads share the
k loop; thread 0 runs the tails.  The special column (ks = 0, j = 1)
is the column for which (j+joff) = 0, so the two branches never touch
the same data.  Energy sums are reduced over the block and added
atomically to wsum[].

Usage: f2cu.py file.f ROUTINE  > fragment
The output is a kernel skeleton with the translated statements; array
references are written with the 1-based macros of gpufield2.cu.
Every reference to a field array in a tail is checked to be in row 1
or nyh+1, and every reference in a loop body to be in row k or k1
(the conditions for running the pieces concurrently).
"""
import re, sys

def read_routine(fname, name):
    lines = open(fname).read().split('\n')
    out = []; on = False
    for l in lines:
        # a leading tab starts a statement in column 7
        m = re.match(r'^( *)\t', l)
        if m: l = '      ' + l[len(m.group(0)):]
        l = l.expandtabs(6)
        if re.match(r'^ +subroutine +%s *\(' % name, l, re.I):
            on = True
        if not on: continue
        if l[:1] in 'cC*!': continue
        if re.match(r'^\s*!', l): continue
        l = l.split('!')[0].rstrip()
        if l.strip() == '': continue
        if len(l) > 5 and l[5] not in ' 0' and l[:5].strip() == '':
            # continuation line
            out[-1] = out[-1].rstrip('&').rstrip() + ' ' + l[6:].strip().lstrip('&').strip()
            continue
        out.append(l.rstrip('&').rstrip())
        if re.match(r'^ +end *$', l): break
    # strip trailing & in free-form-like continuations
    res = []
    for l in out:
        while l.endswith('&'): l = l[:-1].rstrip()
        res.append(l)
    return res

def parse_decls(lines):
    types = {}
    dims = {}
    for l in lines:
        m = re.match(r'^\s*(integer|real|complex|double precision|dimension)\s+(.*)$', l, re.I)
        if not m: continue
        t = m.group(1).lower(); rest = m.group(2)
        # split on commas not inside parentheses
        depth = 0; cur = ''; items = []
        for ch in rest:
            if ch == '(': depth += 1
            if ch == ')': depth -= 1
            if ch == ',' and depth == 0:
                items.append(cur.strip()); cur = ''
            else:
                cur += ch
        items.append(cur.strip())
        for it in items:
            mm = re.match(r'^(\w+)\s*(\((.*)\))?$', it)
            if not mm: continue
            nm = mm.group(1).lower()
            if t != 'dimension':
                types[nm] = t
            if mm.group(3):
                dims[nm] = mm.group(3)
    return types, dims

FORT_OPS = [(r'\.gt\.', ' > '), (r'\.lt\.', ' < '), (r'\.ge\.', ' >= '),
            (r'\.le\.', ' <= '), (r'\.eq\.', ' == '), (r'\.ne\.', ' != '),
            (r'\.and\.', ' && '), (r'\.or\.', ' || '), (r'\.not\.', ' !')]

def tr_expr(e, arrays, locals_):
    s = e
    # Fortran double precision literals: 0.0d0 -> 0.0e0
    s = re.sub(r'(?<![\w.])(\d+\.\d*|\.\d+|\d+)[dD]([+-]?\d+)', r'\1e\2', s)
    for a, b in FORT_OPS:
        s = re.sub(a, b, s, flags=re.I)
    # powers: (expr)**2 and name**2 -> sq(...)
    s = re.sub(r'\*\*\s*2\.?(?![0-9])', '**2', s)
    for _ in range(5):
        s2 = re.sub(r'(\((?:[^()]|\([^()]*\))*\))\*\*2', r'sq\1', s)
        s2 = re.sub(r'([A-Za-z_]\w*(?:\([^()]*\))?)\*\*2', r'sq(\1)', s2)
        if s2 == s: break
        s = s2
    if '**' in s:
        raise SystemExit('unhandled power in: ' + e)
    # field arrays to macros (upper case), locals to [ ]
    def arr(m):
        nm = m.group(1); low = nm.lower()
        if low in arrays:
            return arrays[low] + '('
        if low in locals_:
            return low + '['
        return m.group(0)
    s = re.sub(r'\b([A-Za-z_]\w*)\s*\(', arr, s)
    # close brackets of local arrays: name[ ... ) -> name[ ... ]
    out = ''; stack = []
    i = 0
    while i < len(s):
        ch = s[i]
        if ch == '[':
            stack.append(']'); out += ch
        elif ch == '(':
            stack.append(')'); out += ch
        elif ch == ')':
            out += stack.pop() if stack else ')'
        else:
            out += ch
        i += 1
    s = out
    s = re.sub(r'\babs\(', 'fabs(', s)
    s = re.sub(r'\bfloat\(', '(real_t)(', s)
    s = re.sub(r'\bzero\b', 'czero', s)
    # x*conjg(x) -> cabs2(x) (real part of a complex square)
    s = re.sub(r'([A-Za-z_]\w*(?:\([^()]*\)|\[[^\[\]]*\])?)\s*\*\s*conjg\(\s*\1\s*\)',
               r'cabs2(\1)', s)
    s = re.sub(r'\(([^()]+)\)\s*\*\s*conjg\(\s*\1\s*\)', r'cabs2(\1)', s)
    s = re.sub(r'\s+', ' ', s).strip()
    return s

def tr_stmt(l, arrays, locals_, types):
    t = l.strip()
    lab = re.match(r'^(\d+)\s+(.*)$', t)
    if lab: t = lab.group(2)
    low = t.lower()
    if re.match(r'^continue$', low): return '}'
    m = re.match(r'^do\s+(\d+\s+)?(\w+)\s*=\s*(.*?)\s*,\s*(.*)$', t, re.I)
    if m:
        v = m.group(2); a = tr_expr(m.group(3), arrays, locals_); b = tr_expr(m.group(4), arrays, locals_)
        return 'for (%s = %s; %s <= %s; %s++) {' % (v, a, v, b, v)
    if re.match(r'^end\s*do$', low): return '}'
    m = re.match(r'^if\s*\((.*)\)\s*then$', t, re.I)
    if m: return 'if (%s) {' % tr_expr(m.group(1), arrays, locals_)
    m = re.match(r'^else\s*if\s*\((.*)\)\s*then$', t, re.I)
    if m: return '} else if (%s) {' % tr_expr(m.group(1), arrays, locals_)
    if re.match(r'^else$', low): return '} else {'
    if re.match(r'^end\s*if$', low): return '}'
    m = re.match(r'^if\s*\((.*)\)\s*(\w.*=.*)$', t, re.I)
    if m:
        return 'if (%s) %s' % (tr_expr(m.group(1), arrays, locals_),
                               tr_stmt(m.group(2), arrays, locals_, types))
    m = re.match(r'^(\w+)\s*=\s*(.*)$', t)
    if m and m.group(1).lower() in locals_:
        nm = m.group(1).lower()
        rhs = tr_expr(m.group(2), arrays, locals_)
        if types.get(nm) == 'complex' and re.match(r'^[-+0-9.ed]+$', rhs):
            rhs = 'cmplx(%s,0.0)' % rhs
        return 'for (int ii_ = 0; ii_ < (int) (sizeof(%s)/sizeof(%s[0])); ii_++) %s[ii_] = %s;' % (nm, nm, nm, rhs)
    m = re.match(r'^([\w]+(\s*\(.*?\))?)\s*=\s*(.*)$', t)
    if m:
        lhs = tr_expr(m.group(1), arrays, locals_)
        rhs = tr_expr(m.group(3), arrays, locals_)
        base = m.group(1).split('(')[0].strip().lower()
        if types.get(base) in ('real', 'double precision') and \
           base not in arrays and re.search(r'cabs2|conjg', rhs) is None and \
           re.search(r'\bczero\b', rhs):
            rhs = re.sub(r'\bczero\b', '0.0', rhs)
        return '%s = %s;' % (lhs, rhs)
    raise SystemExit('cannot translate: ' + l)

def check_rows(stmt, arrays, allowed, where):
    for nm, mac in arrays.items():
        for m in re.finditer(r'\b%s\(([^()]*)\)' % mac, stmt):
            idx = [x.strip() for x in m.group(1).split(',')]
            if mac in ('FFC', 'KX', 'KY', 'SIG'):
                continue
            if len(idx) == 3: row = idx[1]
            elif len(idx) == 2: row = idx[0]
            else: continue
            if row not in allowed:
                sys.stderr.write('WARNING %s: row %s in %s\n' % (where, row, stmt))

def main():
    fname, name = sys.argv[1], sys.argv[2]
    lines = read_routine(fname, name)
    types, dims = parse_decls(lines)
    # field arrays: dummy arguments with dimensions
    head = lines[0]
    args = re.search(r'\((.*)\)', head).group(1)
    args = [a.strip().lower() for a in args.split(',')]
    arrays = {}
    for a in args:
        if a in dims: arrays[a] = a.upper()
    locals_ = [v for v in dims if v not in args]
    print('/* ---- %s: declarations ---- */' % name)
    for v, t in sorted(types.items()):
        if v in args: continue
        ct = {'integer': 'int', 'real': 'double', 'complex': 'cplx',
              'double precision': 'double'}[t]
        if v in dims:
            print('   %s %s[%s+1];' % (ct, v, dims[v].split(',')[0] if ',' not in dims[v] else '/*' + dims[v] + '*/'))
        else:
            print('   %s %s;' % (ct, v))
    print('/* ---- %s: arrays %s, locals %s ---- */' % (name, arrays, locals_))
    body = []
    for l in lines[1:]:
        if re.match(r'^\s*(implicit|integer|real|complex|double precision|dimension|parameter|data)\b', l, re.I):
            continue
        if re.match(r'^\s*(return|end)\s*$', l, re.I): continue
        try:
            body.append((l.strip(), tr_stmt(l, arrays, locals_, types)))
        except SystemExit as e:
            body.append((l.strip(), '/* TODO */ ' + str(e)))
    for f, c in body:
        print('   %-70s /* %s */' % (c, f[:60]))

if __name__ == '__main__' and len(sys.argv) == 3:
    main()

# ----------------------------------------------------------------------
# kernel generator
# ----------------------------------------------------------------------
# Fortran real is the working precision real_t of the GPU library;
# double precision (energy sums) stays double
CTYPE = {'complex': 'cplx', 'real': 'real_t', 'integer': 'int',
         'double precision': 'double'}

def gen_kernel(fname, name, kname=None, outputs=None, fixups=None):
    """CUDA kernel equivalent to the Fortran routine name.
    outputs: real dummy arguments computed as nx*ny*sumN (energies);
    they are dropped from the signature and the block sums sumN are
    added to wsum[0..].  fixups: {fortran_line_substring: c_code} to
    insert C code before the first matching statement."""
    lines = read_routine(fname, name)
    types, dims = parse_decls(lines)
    head = lines[0]
    args = [a.strip().lower() for a in re.search(r'\((.*)\)', head).group(1).split(',')]
    outputs = [o.lower() for o in (outputs or [])]
    fixups = fixups or {}
    arrays = {a: a.upper() for a in args if a in dims}
    locals_ = [v for v in dims if v not in args]
    kname = kname or 'gpu_' + name.lower()
    sig = []
    for a in args:
        if a in outputs: continue
        t = types.get(a, 'integer' if a[0] in 'ijklmn' else 'real')
        sig.append(('%s %s[]' if a in dims else '%s %s') % (CTYPE[t], a))
    sig.append('double wsum[]')
    src = ['__global__ void %s(%s) {' % (kname, ', '.join(sig)),
           '/* generated by f2cu.py from %s in %s */' % (name, fname.split('/')[-1])]
    for a, mac in arrays.items():
        d = [x.strip() for x in dims[a].split(',')]
        if len(d) == 1:
            src.append('#define %s(i) %s[(i)-1]' % (mac, a))
        elif len(d) == 2:
            src.append('#define %s(i,k) %s[((i)-1)+(%s)*((k)-1)]' % (mac, a, d[0]))
        else:
            src.append('#define %s(i,k,j) %s[((i)-1)+(%s)*(((k)-1)+(%s)*((j)-1))]' % (mac, a, d[0], d[1]))
    for a in locals_:
        d = [x.strip() for x in dims[a].split(',')]
        if len(d) == 2:
            src.append('#define %s(i,k) %s_[((i)-1)+(%s)*((k)-1)]' % (a, a, d[0]))
    for v, t in sorted(types.items()):
        if v in args: continue
        if v == 'zero':
            src.append('   const cplx czero = cmplx(0.0,0.0);'); continue
        if v in dims:
            d = [x.strip() for x in dims[v].split(',')]
            if len(d) == 1: src.append('   %s %s[%s+1];' % (CTYPE[t], v, d[0]))
            else: src.append('   %s %s_[(%s)*(%s)];' % (CTYPE[t], v, d[0], d[1]))
        else:
            src.append('   %s %s;' % (CTYPE[t], v))
    sums = sorted(set(re.findall(r'\b(sum\d)\b', '\n'.join(lines).lower())))
    if sums:
        src.append('   double *sred;')
        src.append('   SHMEM_DECL(double,shm);')
        src.append('   sred = shm;')
        for sm in sums: src.append('   %s = 0.0;' % sm)
    stmts = []
    for l in lines[1:]:
        if re.match(r'^\s*(implicit|integer|real|complex|double precision|dimension|parameter|data)\b', l, re.I):
            continue
        if re.match(r'^\s*end\s*$', l, re.I): continue
        stmts.append(l.strip())
    gotos = set()
    for s in stmts:
        m = re.match(r'^if\s*\((.*)\)\s*go\s*to\s*(\d+)$', s, re.I)
        if m: gotos.add(m.group(2))
    st = {'depth': 0, 'tail': None, 'afterk': set(), 'kloops': [], 'jdepth': None}
    out = []
    def emit(c):
        out.append('   ' + '   '*st['depth'] + c)
    def close_tail():
        if st['tail'] is not None:
            st['depth'] -= 1; emit('}'); st['tail'] = None
    def open_brace(c):
        emit(c); st['depth'] += 1
    def close_brace(c='}'):
        close_tail()
        d = st['depth']
        st['afterk'].discard(d)
        st['depth'] -= 1
        if st['kloops'] and st['kloops'][-1] == d:
            st['kloops'].pop()
            emit(c)
            st['afterk'].add(st['depth'])
            return
        if st['jdepth'] == d: st['jdepth'] = None
        emit(c)
    used_fix = set()
    for s0 in stmts:
        s = s0
        for key, code in fixups.items():
            if key in s0 and key not in used_fix:
                close_tail()
                for cl in code.split('\n'): emit(cl)
                used_fix.add(key)
        lab = None
        m = re.match(r'^(\d+)\s+(.*)$', s)
        if m: lab, s = m.group(1), m.group(2)
        if lab in gotos:
            close_brace('}  /* label %s */' % lab)
            if re.match(r'^continue$', s, re.I): continue
        if re.match(r'^return$', s, re.I):
            close_tail(); emit('goto done;'); continue
        m = re.match(r'^if\s*\((.*)\)\s*return$', s, re.I)
        if m:
            close_tail(); emit('if (%s) goto done;' % tr_expr(m.group(1), arrays, locals_)); continue
        m = re.match(r'^if\s*\((.*)\)\s*go\s*to\s*(\d+)$', s, re.I)
        if m:
            close_tail(); open_brace('if (!(%s)) {' % tr_expr(m.group(1), arrays, locals_)); continue
        m = re.match(r'^do\s+(\d+\s+)?(\w+)\s*=\s*(.*?)\s*,\s*(.*)$', s, re.I)
        if m and m.group(2).lower() == 'j' and m.group(3).strip() == '1' and st['jdepth'] is None:
            close_tail()
            emit('j = blockIdx.x + 1;')
            open_brace('if (j <= %s) {' % tr_expr(m.group(4), arrays, locals_))
            st['jdepth'] = st['depth']; continue
        if m and m.group(2).lower() == 'k':
            if st['tail'] is not None:
                close_tail(); emit('__syncthreads();')
            a = tr_expr(m.group(3), arrays, locals_); b = tr_expr(m.group(4), arrays, locals_)
            open_brace('for (k = %s + threadIdx.x; k <= %s; k += blockDim.x) {' % (a, b))
            st['kloops'].append(st['depth']); continue
        if re.match(r'^if\s*\(\s*ks\s*\.eq\.\s*0\s*\)\s*then$', s, re.I) and st['jdepth'] is None:
            close_tail(); open_brace('if ((ks == 0) && (blockIdx.x == 0)) {'); continue
        c = tr_stmt(s, arrays, locals_, types)
        if re.match(r'^czero = ', c): continue
        if c.startswith('}'):
            reopen = c.endswith('{')
            close_brace(c)
            if reopen: st['depth'] += 1
            continue
        if re.match(r'^sum\d = sum\d \+ w\w+;$', c) or re.match(r'^w\w+ = 0\.0;$', c):
            close_tail(); emit(c); continue
        m = re.match(r'^(\w+) = real\(nx\)\*real\(ny\)\*(sum\d)(\s*/\s*\w+)?;$', c)
        if m and m.group(1) in outputs:
            close_tail(); emit('/* %s = nx*ny*%s: on the host */' % (m.group(1), m.group(2))); continue
        if st['tail'] is None and st['depth'] in st['afterk']:
            open_brace('if (threadIdx.x == 0) {'); st['tail'] = st['depth']
        emit(c)
        if c.endswith('{'): st['depth'] += 1
    close_tail()
    src += out
    src.append('done:')
    for i, sm in enumerate(sums):
        src.append('   %s = block_sum(%s,sred);' % (sm, sm))
        src.append('   if (threadIdx.x == 0) atomicAdd(&wsum[%d],%s);' % (i, sm))
    for a, mac in arrays.items(): src.append('#undef %s' % mac)
    for a in locals_:
        if ',' in dims[a]: src.append('#undef %s' % a)
    src.append('   return;')
    src.append('}')
    for key in fixups:
        if key not in used_fix: raise SystemExit('fixup not used: ' + key)
    return '\n'.join(src), sums

if __name__ == '__main__' and len(sys.argv) > 3:
    code, sums = gen_kernel(sys.argv[1], sys.argv[2], outputs=sys.argv[3].split(','))
    print(code)
