#!/usr/bin/env python3
"""NASA JPL ephemeris बाट JTK एपका लागि १००-१०० वर्षका टुक्रा (jpl_deNNN_YYYY.bin) र jpl.json बनाउँछ।
GitHub Action ले चलाउँछ; नतिजा out/ मा बन्छ र Release "data" मा जान्छ।
  १८००–२५९९ : सबभन्दा नयाँ de4xx.bsp (हाल DE442)
  २६००–३४९९ : de441_part-2.bsp (लामो अवधिको)
चाहिने: Python मात्र।
"""
import hashlib, json, math, mmap, os, re, struct, sys, urllib.request

BASE = "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/"
RELEASE = "https://github.com/%s/releases/download/data/"
TARGETS = {1: 0, 2: 0, 3: 0, 4: 0, 5: 0, 6: 0, 10: 0, 301: 3}   # target: center
EMRAT = 81.3005682
MIN_DE = 442
SPLIT = 2600
CENTURIES = range(1800, 3500, 100)
YEAR = 365.25 * 86400.0
PAD = 40 * 86400.0

def newest():
    html = urllib.request.urlopen(BASE, timeout=60).read().decode("utf-8", "replace")
    found = [int(n) for n in re.findall(r'href="de(4\d\d)\.bsp"', html)]
    if not found or max(found) < MIN_DE:
        sys.exit("NASA को सूचीमा de%d वा नयाँ फाइल भेटिएन" % MIN_DE)
    return max(found)

def fetch(name):
    if not os.path.exists(name):
        print("डाउनलोड:", BASE + name, flush=True)
        urllib.request.urlretrieve(BASE + name, name + ".part")
        os.replace(name + ".part", name)
    f = open(name, "rb")
    return mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ)

def read_spk(data):
    """{(target, center): (ncoef, init, intlen, nrec, rsize, पहिलो byte)}"""
    if data[:7] != b"DAF/SPK" or data[88:96] != b"LTL-IEEE":
        sys.exit("यो SPK (little-endian) फाइल होइन")
    nd, ni = struct.unpack_from("<ii", data, 8)
    rec = struct.unpack_from("<i", data, 76)[0]
    size = (nd + (ni + 1) // 2) * 8
    segs = {}
    while rec:
        base = (rec - 1) * 1024
        nxt, _, count = struct.unpack_from("<ddd", data, base)
        for k in range(int(count)):
            off = base + 24 + k * size
            target, center, frame, kind, first, last = struct.unpack_from("<6i", data, off + 16)
            if kind != 2 or frame != 1:
                continue
            init, intlen, rsize, n = struct.unpack_from("<4d", data, (last - 4) * 8)
            if (target, center) in segs:
                sys.exit("एउटै ग्रहका धेरै खण्ड भेटिए; यो script ले सम्हाल्दैन")
            segs[(target, center)] = ((int(rsize) - 2) // 3, init, intlen, int(n), int(rsize), (first - 1) * 8)
        rec = int(nxt)
    for t, c in TARGETS.items():
        if (t, c) not in segs:
            sys.exit("फाइलमा ग्रह %d भेटिएन" % t)
    return segs

def position(data, seg, et):
    ncoef, init, intlen, nrec, rsize, start = seg
    i = int((et - init) // intlen)
    if i < 0 or i > nrec:
        sys.exit("मिति फाइलको दायराबाहिर")
    i = min(i, nrec - 1)
    x = 2.0 * (et - init - i * intlen) / intlen - 1.0
    all_c = struct.unpack_from("<%dd" % (3 * ncoef), data, start + i * rsize * 8 + 16)
    out = []
    for axis in range(3):
        c = all_c[axis * ncoef:(axis + 1) * ncoef]
        b1 = b2 = 0.0
        for k in range(ncoef - 1, 0, -1):
            b1, b2 = 2 * x * b1 - b2 + c[k], b1
        out.append(x * b1 - b2 + c[0])
    return out

def sun_moon(data, segs, et):
    """पृथ्वीबाट सूर्य र चन्द्रको (J2000 ecliptic) देशान्तर"""
    moon = position(data, segs[(301, 3)], et)
    emb = position(data, segs[(3, 0)], et)
    sun = position(data, segs[(10, 0)], et)
    if (399, 3) in segs:
        real = position(data, segs[(399, 3)], et)
        if max(abs(real[i] + moon[i] / EMRAT) for i in range(3)) > 0.1:
            sys.exit("पृथ्वी-चन्द्र अनुपात मिलेन")
    e = math.radians(23.4392911)
    def lon(v):
        return math.degrees(math.atan2(v[1] * math.cos(e) + v[2] * math.sin(e), v[0])) % 360
    s = [sun[i] - (emb[i] - moon[i] / EMRAT) for i in range(3)]
    return lon(s), lon([moon[i] * (1 + 1 / EMRAT) for i in range(3)])

def chunk(data, segs, de, century):
    a = (century - 2000) * YEAR - PAD
    b = (century + 100 - 2000) * YEAR + PAD
    keys = [(t, TARGETS[t]) for t in sorted(TARGETS)]
    head = [b"JTKE", struct.pack("<iii", 1, de, len(keys))]
    body = []
    for key in keys:
        ncoef, init, intlen, nrec, rsize, start = segs[key]
        i0 = int(math.floor((a - init) / intlen))
        i1 = int(math.ceil((b - init) / intlen))
        if i0 < 0 or i1 > nrec:
            sys.exit("%d को टुक्रा स्रोत फाइलको दायराबाहिर" % century)
        head.append(struct.pack("<iiidd", key[0], ncoef, i1 - i0, init + i0 * intlen, intlen))
        for i in range(i0, i1):
            p = start + i * rsize * 8
            body.append(data[p + 16:p + rsize * 8])
    return b"".join(head + body)

def main():
    repo = os.environ.get("GITHUB_REPOSITORY", "jtkapp/JTKEphemeris")
    de = newest()
    try:
        old = json.load(urllib.request.urlopen(RELEASE % repo + "jpl.json", timeout=60))
        if old.get("format") == 2 and old.get("de") == de:
            print("DE%d पहिल्यै अद्यावधिक छ" % de)
            return
    except Exception:
        pass
    os.makedirs("out", exist_ok=True)
    near = fetch("de%d.bsp" % de)
    far = fetch("de441_part-2.bsp")
    near_segs, far_segs = read_spk(near), read_spk(far)

    s, m = sun_moon(near, near_segs, 0.0)
    print("जाँच J2000: सूर्य %.4f°, चन्द्र %.4f°" % (s, m))
    if abs(s - 280.377) > 0.1 or abs(m - 223.32) > 0.1:
        sys.exit("जाँच फेल: गणना अपेक्षित मानसँग मिलेन")
    et = (SPLIT - 2000) * YEAR
    one, two = sun_moon(near, near_segs, et), sun_moon(far, far_segs, et)
    if max(abs((one[i] - two[i] + 180) % 360 - 180) for i in range(2)) > 0.01:
        sys.exit("जाँच फेल: DE%d र DE441 जोडिने ठाउँमा मिलेनन्" % de)

    files = []
    for century in CENTURIES:
        use_far = century >= SPLIT
        out = chunk(far if use_far else near, far_segs if use_far else near_segs, 441 if use_far else de, century)
        name = "jpl_de%d_%d.bin" % (441 if use_far else de, century)
        open(os.path.join("out", name), "wb").write(out)
        files.append({"start": century, "file": name, "bytes": len(out), "sha256": hashlib.sha256(out).hexdigest()})
        print("बन्यो: %s %.1f MB" % (name, len(out) / 1e6))
    json.dump({"format": 2, "de": de, "files": files}, open("out/jpl.json", "w"), indent=2)

if __name__ == "__main__":
    main()
