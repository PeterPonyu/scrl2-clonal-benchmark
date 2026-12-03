"""A reader of R's XDR serialization (files written by save() or saveRDS()), in pure Python, for untrusted files.

It builds plain containers and evaluates nothing: closures, promises, calls, environments and byte code are read as
inert records. Large numeric and raw vectors are stepped over (their length is kept, their values are not read), so an
expression matrix is never materialised. Follows src/main/serialize.c of R (ReadItem, ReadBC, ReadBCLang).

    obj = read_rdata(path)                  # dict name -> object for an .RData/.rda file (gzip, bzip2, xz or plain)
    describe(obj)                           # a short summary of the structure

Objects: None (NULL); RVector(type, values, attrs) for atomic vectors, lists and S4 objects; Sym(name); Env; Node for
pairlists, calls and closures. `attr(obj, name)` reads an attribute; `names(obj)` the names.
"""
import bz2
import gzip
import lzma
import struct
import sys

import numpy as np

NILSXP, SYMSXP, LISTSXP, CLOSXP, ENVSXP, PROMSXP, LANGSXP, SPECIALSXP, BUILTINSXP, CHARSXP = 0, 1, 2, 3, 4, 5, 6, 7, 8, 9
LGLSXP, INTSXP, REALSXP, CPLXSXP, STRSXP, DOTSXP, VECSXP, EXPRSXP = 10, 13, 14, 15, 16, 17, 19, 20
BCODESXP, EXTPTRSXP, WEAKREFSXP, RAWSXP, S4SXP = 21, 22, 23, 24, 25
REFSXP, NILVALUE_SXP, GLOBALENV_SXP, UNBOUNDVALUE_SXP, MISSINGARG_SXP, BASENAMESPACE_SXP = 255, 254, 253, 252, 251, 250
NAMESPACESXP, PACKAGESXP, PERSISTSXP, CLASSREFSXP, GENERICREFSXP, BCREPDEF, BCREPREF = 249, 248, 247, 246, 245, 244, 243
EMPTYENV_SXP, BASEENV_SXP, ATTRLANGSXP, ATTRLISTSXP, ALTREP_SXP = 242, 241, 240, 239, 238
CONSTANTS = {NILVALUE_SXP: None, GLOBALENV_SXP: 'GlobalEnv', UNBOUNDVALUE_SXP: 'unbound', MISSINGARG_SXP: 'missing',
             BASENAMESPACE_SXP: 'base namespace', EMPTYENV_SXP: 'EmptyEnv', BASEENV_SXP: 'BaseEnv'}
SKIP_ABOVE = 1_000_000        # numeric or raw vectors longer than this are stepped over


class RVector:
    __slots__ = ('type', 'values', 'attrs', 'length')

    def __init__(self, type_, values, attrs=None, length=None):
        self.type, self.values, self.attrs = type_, values, attrs or {}
        self.length = length if length is not None else (len(values) if values is not None else 0)


class Sym:
    __slots__ = ('name',)

    def __init__(self, name):
        self.name = name


class Env:
    __slots__ = ('frame', 'attrs')

    def __init__(self):
        self.frame, self.attrs = {}, {}


class Node:
    __slots__ = ('type', 'items', 'attrs')

    def __init__(self, type_, items, attrs=None):
        self.type, self.items, self.attrs = type_, items, attrs or {}


def _pairs_to_dict(x):
    if isinstance(x, Node):
        return {(t.name if isinstance(t, Sym) else str(t)): v for t, v in x.items}
    return {}


class Reader:
    def __init__(self, buf):
        self.b, self.p, self.refs = buf, 0, []

    def int(self):
        v = struct.unpack_from('>i', self.b, self.p)[0]
        self.p += 4
        return v

    def length(self):
        n = self.int()
        if n == -1:
            hi, lo = self.int(), self.int()
            n = (hi << 32) + lo
        return n

    def take(self, n):
        s = self.b[self.p:self.p + n]
        self.p += n
        return s

    def string_vec(self):
        if self.int() != 0:
            raise ValueError('names in persistent strings are not supported')
        return [self.item() for _ in range(self.int())]

    def attributes(self, has_attr):
        return _pairs_to_dict(self.item()) if has_attr else {}

    def item(self):
        flags = self.int()
        t = flags & 0xFF
        levels = flags >> 12
        has_attr, has_tag = bool(flags & (1 << 9)), bool(flags & (1 << 10))
        if t in CONSTANTS:
            return CONSTANTS[t]
        if t == REFSXP:
            i = flags >> 8
            return self.refs[(i if i else self.int()) - 1]
        if t == PERSISTSXP:
            s = ('persistent', self.string_vec())
            self.refs.append(s)
            return s
        if t == SYMSXP:
            s = Sym(self.item())
            self.refs.append(s)
            return s
        if t in (PACKAGESXP, NAMESPACESXP):
            s = ('namespace', self.string_vec())
            self.refs.append(s)
            return s
        if t == ENVSXP:
            self.int()                                            # locked
            e = Env()
            self.refs.append(e)
            self.item()                                           # enclosure (not followed)
            frame, hashtab = self.item(), self.item()
            e.frame.update(_pairs_to_dict(frame))
            if isinstance(hashtab, RVector) and hashtab.type == VECSXP:
                for chain in hashtab.values:
                    e.frame.update(_pairs_to_dict(chain))
            e.attrs = _pairs_to_dict(self.item())
            return e
        if t in (LISTSXP, LANGSXP, CLOSXP, PROMSXP, DOTSXP):
            return self.pairlist(t, has_attr, has_tag)
        if t == ALTREP_SXP:
            info, state, attr = self.item(), self.item(), self.item()
            return self.altrep(info, state, _pairs_to_dict(attr))
        if t == EXTPTRSXP:
            s = RVector(EXTPTRSXP, None)
            self.refs.append(s)
            self.item()                                           # protected value, not used
            self.item()                                           # tag, not used
            s.attrs = self.attributes(has_attr)
            return s
        if t == WEAKREFSXP:
            s = RVector(WEAKREFSXP, None)
            self.refs.append(s)
            s.attrs = self.attributes(has_attr)
            return s
        if t in (SPECIALSXP, BUILTINSXP):
            s = RVector(t, [self.take(self.int()).decode('latin-1')])
            s.attrs = self.attributes(has_attr)
            return s
        if t == CHARSXP:
            n = self.int()
            if n == -1:
                return None
            raw = self.take(n)
            return raw.decode('latin-1' if levels & 4 else 'utf-8', errors='replace')
        if t in (LGLSXP, INTSXP, REALSXP, CPLXSXP, RAWSXP):
            n = self.length()
            width = {LGLSXP: 4, INTSXP: 4, REALSXP: 8, CPLXSXP: 16, RAWSXP: 1}[t]
            if n > SKIP_ABOVE:
                self.p += n * width
                vals = None
            elif t in (LGLSXP, INTSXP):
                vals = np.frombuffer(self.take(4 * n), dtype='>i4').astype(np.int64)
            elif t == REALSXP:
                vals = np.frombuffer(self.take(8 * n), dtype='>f8').astype(np.float64)
            elif t == CPLXSXP:
                vals = np.frombuffer(self.take(16 * n), dtype='>f8').astype(np.float64)
            else:
                vals = self.take(n)
            return RVector(t, vals, self.attributes(has_attr), length=n)
        if t == STRSXP:
            n = self.length()
            vals = [self.item() for _ in range(n)]
            return RVector(t, vals, self.attributes(has_attr))
        if t in (VECSXP, EXPRSXP):
            n = self.length()
            vals = [self.item() for _ in range(n)]
            return RVector(t, vals, self.attributes(has_attr))
        if t == BCODESXP:
            reps = [None] * self.int()
            code = self.bc1(reps)
            return Node(BCODESXP, [code], self.attributes(has_attr))
        if t == S4SXP:
            return RVector(S4SXP, None, self.attributes(has_attr))
        raise ValueError(f'unsupported type {t} at byte {self.p}')

    def pairlist(self, t, has_attr, has_tag):
        """LISTSXP chains are read in a loop (not by recursion), so long pairlists do not exhaust the stack."""
        items, attrs = [], {}
        first = True
        while True:
            a = _pairs_to_dict(self.item()) if has_attr else {}
            if first:
                attrs = a
            tag = self.item() if has_tag else None
            car = self.item()
            items.append((tag, car))
            first = False
            if t != LISTSXP:
                cdr = self.item()
                items.append(('cdr', cdr))
                return Node(t, items, attrs)
            nxt = struct.unpack_from('>i', self.b, self.p)[0]
            if nxt & 0xFF != LISTSXP:
                cdr = self.item()
                if cdr is not None:
                    items.append(('cdr', cdr))
                return Node(t, items, attrs)
            self.p += 4
            has_attr, has_tag = bool(nxt & (1 << 9)), bool(nxt & (1 << 10))

    def bc1(self, reps):
        code = self.item()
        consts = []
        for _ in range(self.int()):
            k = self.int()
            if k == BCODESXP:
                consts.append(self.bc1(reps))
            elif k in (LANGSXP, LISTSXP, BCREPDEF, BCREPREF, ATTRLANGSXP, ATTRLISTSXP):
                consts.append(self.bclang(k, reps))
            else:
                consts.append(self.item())
        return Node(BCODESXP, [code, consts])

    def bclang(self, k, reps):
        if k == BCREPREF:
            return reps[self.int()]
        if k in (BCREPDEF, LANGSXP, LISTSXP, ATTRLANGSXP, ATTRLISTSXP):
            pos = -1
            if k == BCREPDEF:
                pos, k = self.int(), self.int()
            has_attr = k in (ATTRLANGSXP, ATTRLISTSXP)
            k = LANGSXP if k == ATTRLANGSXP else LISTSXP if k == ATTRLISTSXP else k
            node = Node(k, [])
            if pos >= 0:
                reps[pos] = node
            if has_attr:
                node.attrs = _pairs_to_dict(self.item())
            tag = self.item()
            car = self.bclang(self.int(), reps)
            cdr = self.bclang(self.int(), reps)
            node.items = [(tag, car), ('cdr', cdr)]
            return node
        return self.item()

    def altrep(self, info, state, attrs):
        """Compact sequences are expanded; wrapper and deferred-string classes return the vector they hold."""
        cls = None
        if isinstance(info, Node) and info.items and isinstance(info.items[0][1], Sym):
            cls = info.items[0][1].name
        if cls in ('compact_intseq', 'compact_realseq') and isinstance(state, RVector) and state.values is not None:
            n, start, step = state.values[:3]
            vals = start + step * np.arange(int(n))
            return RVector(INTSXP if cls == 'compact_intseq' else REALSXP, vals, attrs)
        if isinstance(state, Node) and state.items:
            inner = state.items[0][1]
            if cls == 'deferred_string' and isinstance(inner, RVector) and inner.values is not None:
                vals = [None if (inner.type == INTSXP and v == -2147483648) or (inner.type == REALSXP and np.isnan(v))
                        else (str(int(v)) if inner.type == INTSXP else '%.15g' % v) for v in inner.values]
                return RVector(STRSXP, vals, attrs)
            if isinstance(inner, RVector):
                return RVector(inner.type, inner.values, attrs or inner.attrs, inner.length)
        if isinstance(state, RVector):
            return RVector(state.type, state.values, attrs or state.attrs, state.length)
        return RVector(-1, None, attrs)


def _open(path):
    with open(path, 'rb') as fh:
        head = fh.read(6)
    if head[:2] == b'\x1f\x8b':
        return gzip.open(path, 'rb').read()
    if head[:3] == b'BZh':
        return bz2.open(path, 'rb').read()
    if head[:6] == b'\xfd7zXZ\x00':
        return lzma.open(path, 'rb').read()
    with open(path, 'rb') as fh:
        return fh.read()


def read_rdata(path):
    buf = _open(path)
    if buf[:5] in (b'RDX2\n', b'RDX3\n'):
        buf = buf[5:]
        rds = False
    else:
        rds = True
    if buf[:2] != b'X\n':
        raise ValueError(f'not an XDR serialization (starts {buf[:5]!r})')
    r = Reader(buf)
    r.p = 2
    version = r.int()
    r.p += 8                                                      # writer's and minimum reader's R versions
    if version == 3:
        r.take(r.int())                                           # native encoding
    obj = r.item()
    return obj if rds else _pairs_to_dict(obj)


def attr(obj, name):
    a = getattr(obj, 'attrs', {}) or {}
    v = a.get(name)
    return v.values if isinstance(v, RVector) else v


def names(obj):
    n = attr(obj, 'names')
    return list(n) if n is not None else []


def describe(obj, depth=0, max_depth=2, name=''):
    pad = '  ' * depth
    if isinstance(obj, RVector):
        cls = attr(obj, 'class')
        kind = {LGLSXP: 'logical', INTSXP: 'integer', REALSXP: 'double', STRSXP: 'character', VECSXP: 'list',
                S4SXP: 'S4', RAWSXP: 'raw', CPLXSXP: 'complex', EXPRSXP: 'expression'}.get(obj.type, str(obj.type))
        print(f'{pad}{name}: {kind} length {obj.length}' + (f' class {list(cls)}' if cls is not None else ''))
        if depth < max_depth:
            if obj.type == S4SXP:
                for k, v in obj.attrs.items():
                    if k != 'class':
                        describe(v, depth + 1, max_depth, '@' + k)
            elif obj.type == VECSXP:
                for k, v in zip(names(obj) or [str(i) for i in range(obj.length)], obj.values):
                    describe(v, depth + 1, max_depth, k)
    elif isinstance(obj, Env):
        print(f'{pad}{name}: environment with {len(obj.frame)} bindings')
    elif isinstance(obj, Node):
        print(f'{pad}{name}: node type {obj.type}')
    else:
        print(f'{pad}{name}: {type(obj).__name__} {str(obj)[:60]}')


if __name__ == '__main__':
    sys.setrecursionlimit(100000)
    for k, v in read_rdata(sys.argv[1]).items():
        describe(v, 0, int(sys.argv[2]) if len(sys.argv) > 2 else 2, k)
