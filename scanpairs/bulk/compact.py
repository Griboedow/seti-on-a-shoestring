"""Small Thrift compact codec for Parquet footer and page-index structures.

Metadata only. Column pages and their nested arrays are decoded by PyArrow.
The unsupported compact map type is deliberately rejected.
"""
import io


class Struct(dict):
    def __init__(self):
        super().__init__()
        self.types = {}

    def add(self,key,tag,value):
        self.types[key] = tag
        self[key] = value

    def subset(self,fields):
        copied = Struct()
        for field in fields:
            if field in self:
                copied.add(field,self.types[field],self[field])
        return copied


class Vector(list):
    def __init__(self,tag,items):
        super().__init__(items)
        self.tag = tag


def uint(f):
    n = 0
    for i in range(10):
        b = f.read(1)[0]
        n += (b&127)<<(7*i)
        if b<128:
            return n
    raise ValueError("Malformed compact varint")


def read(f,tag,field=False):
    if tag in (1,2):
        return (tag if field else f.read(1)[0])==1
    if tag==3:
        return f.read(1)[0]
    if tag in (4,5,6):
        x = uint(f)
        return (x>>1)^-(x&1)
    if tag==7:
        return f.read(8)
    if tag==8:
        n = uint(f)
        assert n<8_000_000
        return f.read(n)
    if tag in (9,10):
        b = f.read(1)[0]
        size = b>>4 if b>>4<15 else uint(f)
        assert size<1000000
        return Vector(b&15,[read(f,b&15) for _ in range(size)])
    if tag==12:
        obj = Struct()
        fid = 0
        while True:
            b = f.read(1)[0]
            if not b:
                break
            fid = fid+(b>>4) if (b>>4) else read(f,4)
            assert fid not in obj
            obj.add(fid,b&15,read(f,b&15,True))
        return obj
    raise ValueError(f"Unsupported compact type {tag}")


def load(buf):
    f = io.BytesIO(buf)
    t = read(f,12)
    assert f.tell()==len(buf)
    return t


def unsigned(n):
    assert n>=0
    out = bytearray()
    while n>=128:
        out.append(128+(n&127))
        n >>= 7
    out.append(n)
    return bytes(out)


def dump(obj,tag=12):
    if tag in (1,2):
        return bytes([1 if obj else 2])
    if tag==3:
        return bytes([obj])
    if tag in (4,5,6):
        return unsigned(2*obj if obj>=0 else -2*obj-1)
    if tag==7:
        return obj
    if tag==8:
        return unsigned(len(obj))+obj
    if tag in (9,10):
        head = bytes([(min(15,len(obj))<<4)|obj.tag])
        if len(obj)>=15:
            head += unsigned(len(obj))
        return head+b"".join(dump(item,obj.tag) for item in obj)
    if tag==12:
        out = bytearray()
        prev = 0
        for fid,v in obj.items():
            kind = obj.types[fid]
            if kind in (1,2):
                kind = 1 if v else 2
            diff = fid-prev
            if 1<=diff<=15:
                out.append((diff<<4)|kind)
            else:
                out.append(kind)
                out += dump(fid,4)
            prev = fid
            if kind not in (1,2):
                out += dump(v,kind)
        out.append(0)
        return bytes(out)
    raise ValueError(f"Unsupported compact type {tag}")
