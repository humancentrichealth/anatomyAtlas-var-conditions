# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native comparative authoring for three distinct adult pathology teaching specimens."""
from hashlib import sha256
from math import atan2, cos, exp, pi, sin, sqrt
from pathlib import Path
from struct import unpack_from
from itertools import product, combinations
from functools import lru_cache
from collections import Counter, defaultdict
from time import sleep
import json
import math
import os
import re
import subprocess
import sys

HERE=Path(__file__).resolve().parent
SYNTH=Path("C:/github/synth/target-prod/debug/synth.exe")
SYNTH_SHA="8f482ddbda9bf10644d927b88e6f6a25159f6f4ace2f8bcd087a06382a177e04"
JOB="VAR-CONDITIONS"
PRODUCER="w66-p5-var-conditions-stenosis-cyst"
RUN="canonical"
SLUG="adult-renal-arterial-stenosis-choledocholithiasis-ductal-obstruction-and-encapsulated-serous-cyst-comparison-skl2"
ASSET_IRI=f"urn:qualia:anatomy:medical-atlas:variant:adult-reference:{SLUG}:r2"
FRAGMENTS=("stenotic-arterial-residual-lumen","obstructed-precalculous-ductal-lumen","encapsulated-serous-cyst-cavity")
CAVITIES=[ASSET_IRI+"#"+f for f in FRAGMENTS]
WALL=ASSET_IRI+"#registered-comparison-tissue"
RIGHTS="Copyright (c) 2026 Timothy Charles Holborn"
LICENSE="CC BY-NC-ND 4.0"
LICENSE_IRI="https://creativecommons.org/licenses/by-nc-nd/4.0/"
HEADER=f"# {RIGHTS}\n# {LICENSE} {LICENSE_IRI}\n"
SECTIONS=[
    ("longitudinal-arterial-stenosis",[1.,0.,0.,.052],0),
    ("coronal-calculous-duct",[0.,0.,1.,-.018],1),
    ("axial-displace-only-cyst",[0.,1.,0.,-.05],2),
]
REFINEMENTS=[
    [[.032,.028,-.040],[.083,.073,.004]],
    [[-.024,-.025,.004],[.029,.026,.037]],
    [[.038,.039,-.037],[.077,.062,.001]],
]
CORNERS=((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1))
TETS=((0,1,2,6),(0,2,3,6),(0,3,7,6),(0,7,4,6),(0,4,5,6),(0,5,1,6))
NS="https://schema.qualiadb.org/medical-atlas#"

N=64
ANGLES=[-pi/2+i*2*pi/N for i in range(N)]

def ring(x,y,z,rx,rz,relief=lambda angle:1):
    return [(x+rx*cos(a)*relief(a),y,z-rz*sin(a)*relief(a)) for a in ANGLES]

def clip_loft(name, sections, inward=False, caps=False):
    rings=[reversed(r) if not inward else r for r in sections]
    layout=vibe_sections([[[v*.001 for v in p] for p in r] for r in rings])
    return loft_invoke(name,layout).replace("caps: true",f"caps: {str(caps).lower()}")

def arterio_geometry():
    stations=[
        (-69,-40,-23,7.2,6.8,0),(-69,-36,-23,7.5,7.0,0),(-67,-31,-22,7.8,7.2,0),
        (-63,-26,-21,8.3,7.2,0),(-58,-21,-19,8.1,7.3,.02),(-54,-16,-18,7.7,7.2,.16),
        (-52,-12,-18,7.5,7.0,.55),(-52,-8,-18,7.4,6.8,.94),(-52,-4,-18,7.4,6.8,1),
        (-53,0,-19,7.6,6.9,.78),(-54,5,-20,8.7,7.9,.31),(-57,10,-21,8.8,8.0,.05),
        (-62,16,-22,8,7.4,0),(-67,22,-23,7.6,7.0,0),(-69,27,-24,7.3,6.8,0),(-69,31,-24,7.2,6.8,0)]
    outer=[]
    inner=[]
    baseline=[]
    for x,y,z,rx,rz,plaque in stations:
        outer.append(ring(x,y,z,rx+4.5,rz+4.3,lambda a:1+.026*cos(3*a-.4)))
        baseline.append(ring(x,y,z,rx,rz))
        inner.append(ring(x,y,z,rx,rz,lambda a:1-plaque*(.16+.62*(.5+.5*cos(a-.25))**2)))
    return outer,inner,baseline

def biliary_geometry():
    stations=[
       (-2,-37,-1,6,5.7),(-2,-32,1,6.2,5.9),(-1,-27,6,6.3,6),(-1,-23,12,6.4,6.2),
       (0,-19,16,7.0,7.0),(0,-15,18,10.3,9.2),(0,-11,18,12.3,11.4),
       (1,-7,18.4,12.4,10.8),(2,-2,19,12.8,11.1),(3,4,19.5,13.7,11.3),
       (5,10,20,13.7,11.4),(7,16,18.5,12.8,10.6),(8,22,14,11.5,9.7),
       (9,27,8,9.8,8.6),(9,32,2,8.6,7.3),(9,36,-1,8.0,7.1)]
    inner=[ring(x,y,z,rx,rz,lambda a:1+.028*cos(3*a+.2)) for x,y,z,rx,rz in stations]
    outer=[ring(x,y,z,rx+4.7,rz+4.3,lambda a:1+.04*cos(3*a+1.1)) for x,y,z,rx,rz in stations]
    stone=[]
    for x,y,z,rx,rz in [
       (2.9,-17,19.2,.45,.43),(2.8,-16,19.4,3.2,3.4),(2.8,-14.5,19.3,5.7,5.4),
       (2.6,-12.8,19.1,7.2,6.9),(2.8,-11,19.2,7.45,7.0),(2.8,-9.2,19.4,6.75,6.8),
       (2.6,-7.1,19.8,5.9,5.65),(2.9,-5.4,20.0,3.5,3.3),(3.3,-4.7,20.0,.45,.48)]:
        stone.append(ring(x,y,z,rx,rz,lambda a:1+.057*cos(5*a+.45*y)+.038*cos(8*a-.60*y)))
    return outer,inner,stone

def cyst_geometry():
    host,baseline,cavity=[],[],[]
    for y,rx,rz in [(28,.8,.7),(30,6.8,5.4),(34,12.8,10.3),(39,16.5,12.4),(44,17.5,13.8),
                    (49,17.7,14.3),(54,16.4,13.7),(59,14.9,12.6),(64,12.4,10.5),(68,8.6,7),(71,.9,.8)]:
        profile=lambda a:1+.075*cos(3*a+.2)+.045*cos(5*a+.3)
        bulge=lambda a:profile(a)+.43*exp(-((y-53)/16)**2)*(.5+.5*cos(a-.51))**4
        baseline.append(ring(54,y,-20,rx,rz,profile))
        host.append(ring(54,y,-20,rx,rz,bulge))
    for y,x,z,rx,rz in [(35.1,58,-23,1.2,1.0),(36.2,58,-23,4.5,4.0),(39.3,58.5,-23,8,7.4),
                        (43.6,59,-23,10.8,9.6),(48.5,59.6,-23,12.4,11.0),(52.3,60,-23,12.0,10.6),
                        (57.6,60,-23,10,8.9),(62.2,59.7,-23,6.5,5.8),(65.9,59,-23,1.2,1.05)]:
        cavity.append(ring(x,y,z,rx,rz,lambda a:1+.018*cos(3*a-.2)))
    return host,cavity,baseline

def sculpt_vibe():
    rows=[HEADER.replace("# ","// "), 'requires [capability("capability.invoke")];']
    parts=[]
    for name,(outer,inner,_) in [("artery",arterio_geometry()),("duct",biliary_geometry())]:
        local=[(f"{name}_out",outer,False),(f"{name}_in",inner,True),
               (f"{name}_low_rim",[inner[0],outer[0]],False),(f"{name}_high_rim",[outer[-1],inner[-1]],False)]
        for label,sections,inward in local:
            parts.append(label)
            rows.append(clip_loft(label,sections,inward))
    host,fluid,_=cyst_geometry()
    for label,sections,inward in [("host",host,False),("capsule_inner",fluid,True),("calculus",biliary_geometry()[2],False)]:
        parts.append(label)
        rows.append(clip_loft(label,sections,inward,True))
    rows.append(assemble_vibe("wall_mesh",parts))
    return rows

def probe():
    folder=HERE/"geometry-probe-b"
    rows=sculpt_vibe()
    rows.append(compile_mesh("wall","wall_mesh",WALL))
    export=run_native_source(folder,file_bank(rows,{"anatomy.10d":"wall"}))
    surface_pair_screen(export/"anatomy.10d")
    result=topology_probe(export/"anatomy.10d")
    print(json.dumps(result,indent=2))
    write_json(folder/"topology.json",licensed(**result))
    for key,plane,i in SECTIONS:
        print(key,cut_contours(mesh_surface(export/"anatomy.10d"),plane))
    native(folder,["preview","--asset",export/"anatomy.10d","--out",folder/"preview"],folder/"preview.log")


def sha(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def pin(path, expected=None):
    actual = sha(path)
    if expected and actual != expected:
        raise SystemExit(f"digest mismatch {path}\n expected {expected}\n actual   {actual}")
    return {"path": Path(path).as_posix(), "sha256": actual, "bytes": Path(path).stat().st_size}


def write_text(path, text, overwrite=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        prior = path.read_text(encoding="utf-8")
        if prior != text and not overwrite:
            raise SystemExit(f"refusing to overwrite differing {path}")
        if prior == text:
            return pin(path)
    path.write_text(text, encoding="utf-8", newline="\n")
    return pin(path)


def write_json(path, doc, overwrite=False):
    return write_text(path, json.dumps(doc, indent=2, ensure_ascii=False) + "\n", overwrite=overwrite)


def fmt(value):
    text = f"{value:.9f}".rstrip("0").rstrip(".")
    if text == "-0":
        return "0"
    return text


def vibe_sections(rings):
    rows = []
    for ring_pts in rings:
        body = ",".join("[" + ",".join(fmt(axis) for axis in point) + "]" for point in ring_pts)
        rows.append("[" + body + "]")
    return ",\n".join(rows)


def loft_invoke(name, sections, interpolation="cubic"):
    return f"""let {name} = capability.invoke("hypermedia.manifold.loft", {{
    sections: [
{sections}
    ],
    interpolation: "{interpolation}",
    samples: 2,
    caps: true
}});"""


def identity_from_10d(path):
    data = Path(path).read_bytes()
    if data[:6] != b"10d\0\2\0":
        raise SystemExit(f"not a v2 10d: {path}")
    table, count = unpack_from("<II", data, 56)
    sections = {}
    for j in range(count):
        row = table + 24 * j
        kind = data[row]
        offset, size = unpack_from("<II", data, row + 4)
        sections[kind] = data[offset : offset + size]
    mid = sections.get(15, b"")
    fields = {}
    for j in range(112, len(mid), 48):
        kind = unpack_from("<H", mid, j + 8)[0]
        section = unpack_from("<I", mid, j + 20)[0]
        offset, size = unpack_from("<QQ", mid, j + 28)
        fields.setdefault(kind, []).append(sections.get(section, b"")[offset : offset + size])
    holo = fields.get(0x306, [b""])[0]
    sdfb = fields.get(0x307, [b""])[0]
    cbld = fields.get(0x305, [b""])[0]
    mesh = sections.get(1, b"")
    mesh_vertices = unpack_from("<I", mesh, 4)[0] if len(mesh) >= 12 else 0
    mesh_triangles = unpack_from("<I", mesh, 8)[0] if len(mesh) >= 12 else 0
    blob = data
    return {
        "sha256": sha256(data).hexdigest(),
        "archetype_entity_id": mid[16:32].hex() if len(mid) >= 32 else None,
        "bytes": len(data),
        "typed": {f"0x{kind:03x}": len(payloads) for kind, payloads in sorted(fields.items())},
        "section_types": {f"0x{kind:02x}": len(payload) for kind, payload in sorted(sections.items())},
        "has_sdfb": 0x307 in fields or 24 in sections,
        "has_holo": 0x306 in fields and holo[:4] == b"HOLO",
        "has_cbld": 0x305 in fields,
        "has_aref": 0x301 in fields,
        "has_iovr": 0x302 in fields,
        "has_inst": 0x303 in fields,
        "has_skl2": 0x10 in sections,
        "holo_magic": holo[:4].decode("ascii", errors="replace") if holo else None,
        "sdfb_magic": sdfb[:4].decode("ascii", errors="replace") if sdfb else (
            sections.get(24, b"")[:4].decode("ascii", errors="replace") if 24 in sections else None
        ),
        "cbld_magic": cbld[:4].decode("ascii", errors="replace") if cbld else None,
        "inline_mesh": 1 in sections,
        "mesh_vertex_count": mesh_vertices,
        "mesh_triangle_count": mesh_triangles,
    }


def gpu_busy(text):
    lowered = (text or "").lower()
    return any(
        token in lowered
        for token in (
            "gpu busy",
            "gpu is busy",
            "device busy",
            "resource busy",
            "slot busy",
            "in use by another",
            "vk_error_device_lost",
            "vk_not_ready",
            "failed to create device",
            "queue is busy",
        )
    )


def native(cwd, args, log=None, timeout=3600, check=True, gpu=False):
    pass
    if sha(SYNTH) != SYNTH_SHA:
        raise SystemExit("synth.exe digest is not 0.0.41.21")
    env = os.environ.copy()
    env["SYNTH_INPUT_ROOT"] = r"C:\github"
    env["SYNTH_OUTPUT_ROOT"] = str(HERE)
    command = [str(SYNTH), *map(str, args)]
    delays = (0, 120, 180) if gpu else (0,)
    last = None
    for attempt, delay in enumerate(delays):
        pass
        if delay:
            sleep(delay)
        if log is None:
            result = subprocess.run(
                command, cwd=cwd, env=env, timeout=timeout, capture_output=True, encoding="utf-8"
            )
            text = (result.stdout or "") + "\n" + (result.stderr or "")
        else:
            log.parent.mkdir(parents=True, exist_ok=True)
            mode = "wb" if attempt == 0 else "ab"
            with log.open(mode) as handle:
                if attempt:
                    handle.write(f"\n--- GPU retry after {delay}s ---\n".encode("utf-8"))
                result = subprocess.run(
                    command, cwd=cwd, env=env, timeout=timeout, stdout=handle, stderr=subprocess.STDOUT
                )
            text = log.read_text(encoding="utf-8", errors="replace") if result.returncode else ""
        last = result
        if result.returncode == 0:
            return result
        if not gpu or not gpu_busy(text) or attempt == len(delays) - 1:
            if check:
                raise subprocess.CalledProcessError(result.returncode, command, output=text)
            return result
    return last


def compile_mesh(variable, mesh, entity):
    return f'let {variable} = capability.invoke("hypermedia.manifold.compile_10d", {{mesh: {mesh}, entity_iri: "{entity}"}});'


def file_bank(rows, entries):
    return "\n".join(rows) + "\nlet mut asset = {files: [\n" + ",\n".join(
        f'{{key: "{key}", resource: {handle}}}' for key,handle in entries.items()
    ) + "\n]};\n"


def preflight(vibe):
    forbidden = r'seal_leaf_assembly_10d|compile_vertebrate_anatomy_10d|import_mesh|fovea_cutter|op\s*:\s*"union"|scale\s*:\s*\[\s*-1'
    if re.search(forbidden,vibe) or re.search(r'anatomy-wave66-[^/"]*\.q42',vibe):
        raise ValueError("Generated Vibe failed native operation and locality preflight")


def assemble_vibe(name, keys):
    parts = ",".join(f'{{key: "{key}", mesh: {key}}}' for key in keys)
    return f'let {name}_parts = capability.invoke("hypermedia.manifold.sweep_assembly_profile", {{title: "{name}", parts: [{parts}]}});\nlet {name} = capability.invoke("hypermedia.manifold.realize_instances", {{instances: {{prototype: {name}_parts.mesh, points: [[0,0,0]]}}}});'


def mesh_sections(path):
    """Read canonical quantized vertices and the native index buffer."""
    data = path.read_bytes()
    table, count = unpack_from("<II",data,56)
    start, length = next(
        unpack_from("<II", data, table+24*i+4) for i in range(count)
        if data[table+24*i] == 1
    )
    mesh = data[start:start+length]
    flags, verts, tris = unpack_from("<H2xII",mesh,0)
    positions = [unpack_from("<3H",mesh,40+6*i) for i in range(verts)]
    face_format = "<3H" if flags & 1 else "<3I"
    width = 6 if flags & 1 else 12
    faces = [unpack_from(face_format,mesh,40+6*verts+width*j) for j in range(tris)]
    mins = unpack_from("<3f",mesh,12)
    maxs = unpack_from("<3f",mesh,24)
    return positions, faces, mins, maxs


def mesh_surface(path):
    quantized,faces,lo,hi = mesh_sections(path)
    points = [tuple(a+(b-a)*q/65535 for q,a,b in zip(p,lo,hi)) for p in quantized]
    return [tuple(points[i] for i in tri) for tri in faces]


def topology_probe(path):
    vertices,faces,lo,hi = mesh_sections(path)
    counts = Counter()
    signs = Counter()
    adjacent = defaultdict(set)
    degenerate = 0
    for f in faces:
        triangle = [vertices[i] for i in f]
        if len(set(triangle))<3:
            degenerate += 1
            continue
        for a,b in zip(triangle,triangle[1:]+triangle[:1]):
            edge = tuple(sorted((a,b)))
            counts[edge] += 1
            signs[edge] += 1 if a<b else -1
            adjacent[a].add(b)
            adjacent[b].add(a)
    unseen = set(adjacent)
    components = []
    lookup = {}
    while unseen:
        root = unseen.pop()
        stack = [root]
        component = [root]
        index = len(components)
        lookup[root] = index
        while stack:
            point=stack.pop()
            fresh = adjacent[point]&unseen
            stack.extend(fresh)
            component.extend(fresh)
            lookup.update((p,index) for p in fresh)
            unseen.difference_update(fresh)
        bounds = [[lo[a]+(hi[a]-lo[a])*func(q[a] for q in component)/65535 for a in range(3)]
                  for func in (min,max)]
        components.append({"vertices":len(component),"boundsM":bounds,"signedVolumeMm3":0.0,
                           "openEdges":0,"nonmanifoldEdges":0,"windingDefects":0})
    for (a,b),count in counts.items():
        comp = components[lookup[a]]
        comp["openEdges"] += count==1
        comp["nonmanifoldEdges"] += count>2
        comp["windingDefects"] += signs[(a,b)]!=0
    for a,b,c in mesh_surface(path):
        q = tuple(round((v-u)*65535/(w-u)) for v,u,w in zip(a,lo,hi))
        cross = (b[1]*c[2]-b[2]*c[1], b[2]*c[0]-b[0]*c[2], b[0]*c[1]-b[1]*c[0])
        components[lookup[q]]["signedVolumeMm3"] += 1e9*sum(x*y for x,y in zip(a,cross))/6
    negative = sum(c["signedVolumeMm3"]<0 for c in components)
    strict = len(components)==5 and negative==1 and degenerate==0 and all(
        not(c["openEdges"] or c["nonmanifoldEdges"] or c["windingDefects"]) for c in components)
    return {"triangles":len(faces),"degenerateTriangles":degenerate,"components":components,
            "negativeComponents":negative,"pass":strict}


def surface_pair_screen(leaf):
    from collections import defaultdict
    folder=leaf.parent
    points,faces,lo,hi=mesh_sections(leaf)
    points=[tuple(a+(b-a)*q/65535 for q,a,b in zip(p,lo,hi)) for p in points]
    size=.005
    data=[]
    bins=defaultdict(list)

    def subtract(a,b):
        return tuple(x-y for x,y in zip(a,b))

    def cross(a,b):
        return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])

    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))

    def pierces(p,q,t):
        a,e1,e2=t
        ray=subtract(q,p)
        normal=cross(ray,e2)
        denom=dot(e1,normal)
        if abs(denom)<1e-14:
            return False
        d=subtract(p,a)
        u=dot(d,normal)/denom
        if not -1e-7<=u<=1+1e-7:
            return False
        e=cross(d,e1)
        v=dot(ray,e)/denom
        s=dot(e2,e)/denom
        return -1e-7<=v and u+v<=1+1e-7 and 1e-7<s<1-1e-7

    results=[]
    candidate_pairs=0
    for key,tri in enumerate(faces):
        vertices=tuple(points[i] for i in tri)
        minimum=tuple(min(v[i] for v in vertices) for i in range(3))
        maximum=tuple(max(v[i] for v in vertices) for i in range(3))
        local_bins=list(product(*(range(math.floor(first/size),math.floor(last/size)+1) for first,last in zip(minimum,maximum))))
        found=set(i for bin in local_bins for i in bins[bin])
        v,u,w=vertices
        shape=(v,subtract(u,v),subtract(w,v))
        face_set=set(tri)
        for i in found:
            past,rest,lower,upper,record=data[i]
            if face_set & past or any(a>d or c>b for a,b,c,d in zip(minimum,maximum,lower,upper)):
                continue
            candidate_pairs+=1
            if (any(pierces(p,q,record) for p,q in zip(vertices,vertices[1:]+vertices[:1]))
                or any(pierces(p,q,shape) for p,q in zip(rest,rest[1:]+rest[:1]))):
                results.append({"triangles":[i,key],"triangleVertices":[rest,vertices]})
        data.append((face_set,vertices,minimum,maximum,shape))
        for bin in local_bins:
            bins[bin].append(key)
    write_json(folder/"triangle-crossings.json",{"copyright":RIGHTS,"license":LICENSE,"licenseUri":LICENSE_IRI,"sizeM":size,"triangleCount":len(faces),"testedPairs":candidate_pairs,
                                           "nonAdjacentCrossings":results,
                                           "method":"Binned 3D nonadjacent edge-triangle piercing with AABB overlap and barycentric segment bounds."})
    print("3D crossings",len(results),"candidate pairs",candidate_pairs,flush=True)


def cut_contours(surface, plane):
    """Measure closed cavity contours in the native triangle surface."""
    pivot = max(range(3), key=lambda axis: abs(plane[axis]))
    axes = [axis for axis in range(3) if axis != pivot]
    graph = defaultdict(set)
    for triangle in surface:
        values = [sum(p[i]*plane[i] for i in range(3)) + plane[3] for p in triangle]
        hits = set()
        for i in range(3):
            j = (i + 1) % 3
            if (values[i] < 0) == (values[j] < 0):
                continue
            t = values[i] / (values[i] - values[j])
            hits.add(tuple(round((triangle[i][axis] + t*(triangle[j][axis] - triangle[i][axis])) * 1e8)
                           for axis in axes))
        if len(hits) == 2:
            first, second = hits
            graph[first].add(second)
            graph[second].add(first)
    remaining = set(graph)
    loops = []
    open_vertices = sum(len(neighbors) != 2 for neighbors in graph.values())
    while remaining:
        first = min(remaining)
        stack, component = [first], {first}
        while stack:
            point = stack.pop()
            unseen = graph[point] - component
            component.update(unseen)
            stack.extend(unseen)
        remaining.difference_update(component)
        if len(component) < 3 or any(len(graph[point]) != 2 for point in component):
            continue
        points, visited = [first], {first}
        previous, point = first, min(graph[first])
        while point not in visited:
            points.append(point)
            visited.add(point)
            following, = graph[point] - {previous}
            previous, point = point, following
        if point != first or visited != component:
            raise ValueError("Closed mesh section failed to trace a simple polygon")
        pairs = list(zip(points, points[1:] + points[:1]))
        moments = [(a[0]*b[1]-a[1]*b[0], a, b) for a, b in pairs]
        twice_area = sum(c for c, _, _ in moments)
        if abs(twice_area) < 1:
            continue
        xyz = [0.0, 0.0, 0.0]
        for k, axis in enumerate(axes):
            xyz[axis] = sum(c*(a[k]+b[k]) for c, a, b in moments) * 1e-8 / (3*twice_area)
        xyz[pivot] = -(plane[3] + sum(plane[axis]*xyz[axis] for axis in axes)) / plane[pivot]
        area = abs(twice_area) * 0.5 * 1e-10 / abs(plane[pivot])
        loops.append((points, {"centroidM": xyz, "areaMm2": area}))

    def contains(polygon, point):
        x, y = point
        inside = False
        for p, q in zip(polygon, polygon[1:] + polygon[:1]):
            if (p[1] > y) != (q[1] > y):
                inside ^= x < p[0] + (q[0] - p[0]) * (y - p[1]) / (q[1] - p[1])
        return inside

    cavities = [meta for polygon, meta in loops
                if sum(contains(outer, polygon[0]) for outer, other in loops
                       if other["areaMm2"] > meta["areaMm2"]) % 2]
    return {"openVertices": open_vertices, "wallAndCavityContourCount": len(loops), "cavities": cavities,
            "loops":[{**meta,"nestingDepth":sum(contains(outer,polygon[0]) for outer, other in loops
                                 if other["areaMm2"]>meta["areaMm2"])} for polygon,meta in loops]}


def unit_plane(values):
    mag = sqrt(sum(x*x for x in values[:3]))
    return [x/mag for x in values]


def run_native_source(folder,vibe):
    folder.mkdir(exist_ok=True,parents=True)
    path=folder/"source.vibe"
    write_text(path,vibe)
    preflight(path.read_text(encoding="utf-8"))
    native(folder,["produce","--profile","files","--quality-profile","production16",
           "--source",path,"--out",folder/"source-leaf.hmc","--export-dir",folder/"export"],folder/"produce.log")
    return folder/'export'


def seal_source(index, refine=False, extra=False):
    rows=sculpt_vibe()
    data = f', refinement_bounds: {json.dumps(REFINEMENTS[index])}' if refine else ''
    rows.append(f'''let sealed = capability.invoke("hypermedia.manifold.seal_sdf_brick_10d", {{
       mesh: wall_mesh, entity_iri: "{ASSET_IRI}", wall_iri: "{WALL}", lumen_iri: "{CAVITIES[index]}",
       resolution: {56 if index==0 else 48}, padding: 0.003, narrow_band_voxels: 4.0{data}
    }});''')
    key,plane,_ = SECTIONS[index]
    entries={"wall-source.10d":"sealed.asset","wall-source.sdfb":"sealed.field"}
    rows.append(f'''let cut = capability.invoke("hypermedia.manifold.configure_interactive_cutaway", {{
       source: sealed.asset, plane_abcd: {json.dumps(plane)}
    }});''')
    entries[f"sections/{key}.json"]="cut.descriptor"
    if index == 0:
        root=ASSET_IRI+"#pathological-comparison-root"
        joints = []
        for i,iri in enumerate([root,*CAVITIES]):
            parent = "parent: 0," if i else ""
            joints.append(f'''{{iri: "{iri}", {parent} swing_twist_rad: [0,0,0,0],
        solver_regime: 0, cortical_bmd_mg_cm3: 0, trabecular_bv_tv: 0, bone_length_m: 0.01,
        segment_mass_kg: 0.001, epistemic_tier: 6, observation_method: 0, confidence_q8: 170,
        flags: 0, provenance_assertion_idx: 0}}''')
        rows.append('let rigged = capability.invoke("hypermedia.kinetics.compile_skl2_rig", '
                    '{source: sealed.asset, joints: ['+ ",".join(joints) + ']});')
        entries.update({f"{SLUG}.10d":"rigged.container_10d",f"{SLUG}.sdfb":"sealed.field"})
    return file_bank(rows,entries), entries


def package_dir():
    return HERE / RUN


def heartbeat():
    return None


def read_label(vault, iri, label):
    query = f"SELECT ?p ?label WHERE {{ <{iri}> ?p ?label }}"
    result = native(HERE,["sparql","--vault",vault,"--query",query,"--format","json","--limit",180])
    bindings = json.loads(result.stdout).get("bindings",[])
    labels = [str(row["?label"]).removesuffix("@en") for row in bindings
              if str(row.get("?p","")).endswith(("#label","preferred_name","hasExactSynonym"))]
    if label.casefold() not in {x.casefold() for x in labels}:
        raise ValueError(f"Missing {label} at {iri}: {labels}")
    return {"vault":pin(vault),"iri":iri,"requiredLabel":label,"returnedLabels":labels}


def rdf_header():
    return HEADER+f"""@prefix a: <{NS}> .
@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix fma: <http://purl.org/sig/ont/fma/> .
@prefix sh: <http://www.w3.org/ns/shacl#> .
@prefix xsd: <http://www.w3.org/2001/XMLSchema#> .
"""


def local(fragment):
    return f"<{ASSET_IRI}#{fragment}>"


def expand_anatomy_terms(source):
    # The pinned N3 compiler reliably preserves one fully expanded triple per line.
    tokens = re.compile(r'<[^>]+>|"(?:\\.|[^"\\])*"|[;,]|[^\s;,]+')
    vocabulary = {"a":NS, "rdfs":"http://www.w3.org/2000/01/rdf-schema#",
                  "dct":"http://purl.org/dc/terms/", "fma":"http://purl.org/sig/ont/fma/"}
    def term(value):
        if value=="a":
            return "<http://www.w3.org/1999/02/22-rdf-syntax-ns#type>"
        prefix,sep,suffix=value.partition(":")
        if sep and prefix in vocabulary:
            return f"<{vocabulary[prefix]}{suffix}>"
        return value
    output=[HEADER]
    for line in source.splitlines():
        if not line or line.startswith(("#","@")):
            continue
        words=tokens.findall(line)
        subject=None
        predicate=None
        for word in words:
            if word==".":
                subject=predicate=None
            elif word==";":
                predicate=None
            elif word==",":
                continue
            elif subject is None:
                subject=term(word)
            elif predicate is None:
                predicate=term(word)
            else:
                output.append(f"{subject} {predicate} {term(word)} .")
    return "\n".join(output)+"\n"


def overlay_authorship():
    return rdf_header()+f'<{ASSET_IRI}> dct:creator "Timothy Charles Holborn" ; dct:rights "{RIGHTS}" ; dct:license <{LICENSE_IRI}> .\n'


def sparql_read(folder,vault,query):
    raw=native(folder,["sparql","--vault",vault,"--query",query,"--format","json","--limit",1000])
    return json.loads(raw.stdout).get("bindings",[])


def licensed(**fields):
    return dict(copyright=RIGHTS,license=LICENSE,licenseIri=LICENSE_IRI,**fields)


def verify_overlay():
    folder=package_dir()
    result=native(folder,["verify-outputs",folder/"export"],timeout=600)
    log=folder/"native-verify.log"
    write_text(log,result.stdout+"\n"+result.stderr)
    return log


def validate_overlay(leaf):
    folder=package_dir()
    _,_,lo,hi=mesh_sections(leaf)
    modeled={
        "height_or_length_m":(hi[1]-lo[1],"Derived"),
        "body_mass_kg":(None,"Unknown"),
        "cortical_bmd_g_cm3":(None,"Unknown"),
        "kinematic_solver_regime":("Static SKL2 pathology comparison registration","ModelAssumption"),
        "joint_swing_twist_limits":([0,0,0,0],"ModelAssumption"),
        "musculotendon_actuation_pathways":(None,"Unknown"),
        "multiscale_strata_l0_l6":(["L0","L1","L2","L3","L4","L5","L6QuantumPhysics"],"Derived"),
        "modeled_comparison_specimens":(3,"ModelAssumption"),
        "donor_controls":(None,"Unknown"),
    }
    ledger={"copyright":RIGHTS,"license":LICENSE,"licenseIri":LICENSE_IRI,"source":pin(leaf),
            "subject_class":"HumanAnatomy","fields":[{"name":key,"value":value,"claim_basis":basis}
            for key,(value,basis) in modeled.items()]}
    write_json(folder/"model-parameter-ledger.json",ledger)
    args={"subject_class":"HumanAnatomy","asset_10d_path":str(leaf),"fields":ledger["fields"],
          "data_ttl":(folder/"element.n3").read_text(encoding="utf-8"),
          "shapes_ttl":(folder/"element.shacl.ttl").read_text(encoding="utf-8")}
    messages=[
        {"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-03-26",
         "capabilities":{},"clientInfo":{"name":PRODUCER,"version":"1"}}},
        {"jsonrpc":"2.0","method":"notifications/initialized"},
        {"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"synth_validate_model","arguments":args}},
    ]
    env=dict(os.environ,SYNTH_INPUT_ROOT=r"C:\github",SYNTH_OUTPUT_ROOT=str(HERE))
    pin(SYNTH,SYNTH_SHA)
    result=subprocess.run([str(SYNTH),"mcp"],cwd=folder,env=env,
        input="\n".join(map(json.dumps,messages))+"\n",capture_output=True,encoding="utf-8",timeout=180,check=True)
    response=next(row for row in map(json.loads,result.stdout.splitlines()) if row.get("id")==2)
    log=folder/"native-model-validation.json"
    write_json(log,{"copyright":RIGHTS,"license":LICENSE,"licenseIri":LICENSE_IRI,"response":response})
    return log


def reopen_overlay():
    folder=package_dir()
    hmc=folder/f"{SLUG}.hmc"
    target=folder/"strict"/hmc.name
    target.parent.mkdir(exist_ok=True)
    if not target.exists():
        native(folder,["produce","--reopen",hmc,"--out",target,"--export-dir",target.parent/"export"],
               folder/"native-reopen.log")
    assert sha(target)==sha(hmc)
    return True,target


def preview_overlay():
    folder=package_dir()
    preview=folder/"preview"
    if not preview.exists():
        native(folder,["preview","--asset",folder/"export"/f"{SLUG}.10d","--out",preview,
          "--hmc",folder/f"{SLUG}.hmc","--asset-key",f"outputs/{SLUG}.10d"],folder/"native-preview.log")
    return preview


def field_lattice(path):
    raw=path.read_bytes()
    version,encoding,count=unpack_from("<HBxI",raw,4)
    assert raw[:4]==b"SDFB" and version in (2,3) and encoding==1
    origin=unpack_from("<3f",raw,12)
    spacing=unpack_from("<3f",raw,24)
    scale=unpack_from("<f",raw,36)[0]
    size=tuple(8*n for n in unpack_from("<3I",raw,40))
    stride=(len(raw)-64)//count
    levels=defaultdict(dict)
    for i in range(count):
        start=64+i*stride
        x,y,z,level=unpack_from("<IIIB",raw,start)
        masks=unpack_from("<8Q",raw,start+64+2*512)
        for j,val in enumerate(unpack_from("<512h",raw,start+64)):
            levels[level][(x*8+j%8,y*8+j//8%8,z*8+j//64)]=val*scale if val else (
                -scale/4 if masks[j//64]&(1<<(j%64)) else scale/4)
    top=max(levels)
    factor=2**top
    spacing=tuple(value/factor for value in spacing)
    size=tuple((n-1)*factor+1 for n in size)
    @lru_cache(maxsize=None)
    def distance(cell,level=top):
        value=levels[level].get(cell)
        if value is not None:
            return value
        if level==0:
            return 32767*scale
        weights=[[(v//2,1.)] if v%2==0 else [(v//2,.5),(v//2+1,.5)] for v in cell]
        mixed=sum(wx*wy*wz*distance((x,y,z),level-1) for (x,wx),(y,wy),(z,wz) in product(*weights))
        return scale/4 if level==top and mixed==0. else mixed
    return origin,spacing,size,top,distance


def native_plane_apertures(lattice,plane):
    origin,spacing,dims,_,distance=lattice
    pivot=max(range(3),key=lambda i:abs(plane[i]))
    u,v=[i for i in range(3) if i!=pivot]
    epsilon=min(spacing)*1e-8
    parent=[]
    areas=[]
    moments=[]
    bounds=[]
    exterior=[]
    shared={}
    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i
    def weld(i,j):
        i,j=root(i),root(j)
        if i!=j:
            parent[max(i,j)]=min(i,j)
    def world(cell):
        return tuple(a+b*c for a,b,c in zip(origin,spacing,cell))
    def section_distance(point):
        return sum(a*b for a,b in zip(plane,point))+plane[3]
    def mix(a,b,t):
        return tuple(x+(y-x)*t for x,y in zip(a,b))
    def edge_of_domain(keys):
        return any(all(vertex[axis]==wall for key in keys for vertex in key)
                   for axis in range(3) for wall in (0,dims[axis]-1))
    for ix,iy in product(range(dims[u]-1),range(dims[v]-1)):
        xyz=[0,0,0]
        xyz[u],xyz[v]=ix,iy
        starts=[]
        for ox,oy in product((0,1),repeat=2):
            chart=plane[3]+plane[u]*(origin[u]+(ix+ox)*spacing[u])+plane[v]*(origin[v]+(iy+oy)*spacing[v])
            starts.append((-chart/plane[pivot]-origin[pivot])/spacing[pivot])
        low=max(0,math.floor(min(starts))-1)
        high=min(dims[pivot]-2,math.ceil(max(starts)))
        for iz in range(low,high+1):
            xyz[pivot]=iz
            nodes=[tuple(a+b for a,b in zip(xyz,offset)) for offset in CORNERS]
            pos=list(map(world,nodes))
            dist=[section_distance(p) for p in pos]
            dist=[0 if abs(d)<=epsilon else d for d in dist]
            sdf=list(map(distance,nodes))
            for tet in TETS:
                if not (min(dist[i] for i in tet)<0<=max(dist[i] for i in tet)):
                    continue
                poly=[(pos[i],sdf[i],(nodes[i],nodes[i])) for i in tet if dist[i]==0]
                for i,j in combinations(tet,2):
                    if dist[i]*dist[j]<0:
                        t=dist[i]/(dist[i]-dist[j])
                        poly.append((mix(pos[i],pos[j],t),sdf[i]+(sdf[j]-sdf[i])*t,tuple(sorted((nodes[i],nodes[j])))))
                if len(poly)<3 or max(p[1] for p in poly)<=0:
                    continue
                center=[sum(p[0][axis] for p in poly)/len(poly) for axis in (u,v)]
                poly.sort(key=lambda p:atan2(p[0][v]-center[1],p[0][u]-center[0]))
                pairs=list(zip(poly,poly[1:]+poly[:1]))
                clipped=[]
                for (a,fa,_),(b,fb,_) in pairs:
                    if fa>0:
                        clipped.append(a)
                    if fa*fb<0:
                        clipped.append(mix(a,b,fa/(fa-fb)))
                if len(clipped)<3:
                    continue
                shoelace=[(a[u]*b[v]-a[v]*b[u],a,b) for a,b in zip(clipped,clipped[1:]+clipped[:1])]
                twice=sum(c for c,_,_ in shoelace)
                if abs(twice)<1e-17:
                    continue
                area=abs(twice)*.5/abs(plane[pivot])
                index=len(parent)
                parent.append(index)
                areas.append(area)
                moments.append([sum(c*(a[k]+b[k]) for c,a,b in shoelace)/(3*twice)*area for k in range(3)])
                bounds.append([[min(p[k] for p in clipped) for k in range(3)],[max(p[k] for p in clipped) for k in range(3)]])
                border=False
                for a,b in pairs:
                    if max(a[1],b[1])<=0:
                        continue
                    keys=tuple(sorted((a[2],b[2])))
                    border|=edge_of_domain(keys) or (a[1]>0 and edge_of_domain((a[2],)))
                    if keys in shared:
                        weld(index,shared[keys])
                    else:
                        shared[keys]=index
                exterior.append(border)
    groups=defaultdict(list)
    for i in range(len(parent)):
        groups[root(i)].append(i)
    apertures=[]
    for group in groups.values():
        if any(exterior[i] for i in group):
            continue
        area=sum(areas[i] for i in group)
        if area<1e-9:
            continue
        centroid=[sum(moments[i][k] for i in group)/area for k in range(3)]
        centroid[pivot]=-(plane[3]+plane[u]*centroid[u]+plane[v]*centroid[v])/plane[pivot]
        apertures.append({"areaMm2":area*1e6,
                          "centroidMm":[d*1000 for d in centroid],
                          "boundsMm":[[func(bounds[i][j][k] for i in group)*1000 for k in range(3)]
                                      for j,func in enumerate((min,max))],
                          "positivePatchCount":len(group)})
    return sorted(apertures,key=lambda d:d["areaMm2"],reverse=True)


def sample_tetra(lattice,mm):
    origin,spacing,dims,_,distance=lattice
    grid=[(x*.001-o)/d for x,o,d in zip(mm,origin,spacing)]
    base=[math.floor(g) for g in grid]
    if any(b<0 or b>=n-1 for b,n in zip(base,dims)):
        return None
    values=[g-b for g,b in zip(grid,base)]
    order=sorted(range(3),key=lambda i:values[i],reverse=True)
    weights=[1-values[order[0]],values[order[0]]-values[order[1]],values[order[1]]-values[order[2]],values[order[2]]]
    vertex=base[:]
    out=weights[0]*distance(tuple(vertex))
    for idx,axis in enumerate(order):
        vertex[axis]+=1
        out+=weights[idx+1]*distance(tuple(vertex))
    return out


def section_bytes(path, want):
    data=path.read_bytes()
    table,count=unpack_from("<II",data,56)
    for i in range(count):
        row=table+24*i
        if data[row]==want:
            pos,size=unpack_from("<II",data,row+4)
            return data[pos:pos+size]
    raise ValueError(f"Missing 10D section {want}")

if __name__=="__main__" and "--probe" in sys.argv:
    probe()

def split_pass(index,refine):
    folder=HERE/("signed-refined-b" if refine else "signed-basic-b")/FRAGMENTS[index]
    vibe,_=seal_source(index,refine)
    return run_native_source(folder,vibe)

if __name__=="__main__" and "--seal" in sys.argv:
    split_pass(int(sys.argv[-1]),"--refine" in sys.argv)

def details():
    folder=HERE/"registered-controls-b"
    rows=[HEADER.replace("# ","// "), 'requires [capability("capability.invoke")];']
    _,stenotic,baseline=arterio_geometry()
    _,duct,stone=biliary_geometry()
    host,cavity,unexpanded=cyst_geometry()
    parts=[
      ("arterial-normal-reference",baseline,"renal-artery-unstenosed-control"),
      ("arterial-stenotic-residual-cast",stenotic,FRAGMENTS[0]),
      ("calculus-isolated",stone,"common-bile-duct-calculus"),
      ("biliary-outer-lumen-envelope",duct,FRAGMENTS[1]),
      ("unexpanded-host-control",unexpanded,"renal-cortical-host-control"),
      ("displaced-host-envelope",host,"renal-cortical-host"),
      ("serous-fluid-cast",cavity,FRAGMENTS[2]),
    ]
    entries={}
    for key,rings,fragment in parts:
        label=key.replace("-","_")
        file=label+"_leaf"
        rows.append(clip_loft(label,rings,caps=True))
        rows.append(compile_mesh(file,label,ASSET_IRI+"#"+fragment))
        entries[key+".10d"]=file
    exp=run_native_source(folder,file_bank(rows,entries))
    for key in ("arterial-stenotic-residual-cast", "calculus-isolated", "biliary-outer-lumen-envelope",
                "unexpanded-host-control","displaced-host-envelope","serous-fluid-cast"):
        native(folder,["preview","--asset",exp/f"{key}.10d","--out",folder/key],folder/f"{key}-preview.log")

if __name__=="__main__" and "--details" in sys.argv:
    details()


VAULT_FMA=Path("C:/github/ontology/biomedical/FMA/fma.q42")
VAULT_UBERON=Path("C:/github/ontology/biomedical/uberon/uberon.q42")
REFERENCES=[
    ("renal-artery",14751,"Renal artery","0001184","renal artery"),
    ("common-bile-duct",14667,"Common bile duct","0001174","common bile duct"),
    ("renal-cortical-host",7203,"Kidney","0002113","kidney"),
]
SOURCES=(
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC6281555/",
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC3228616/",
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC10963047/",
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC12246638/",
)

def confirm_identity():
    pin(SYNTH,SYNTH_SHA)
    return [read_label(vault,iri,label) for _,fma,fl,uberon,ul in REFERENCES
            for vault,iri,label in [(VAULT_FMA,f"http://purl.org/sig/ont/fma/fma{fma}",fl),
                                    (VAULT_UBERON,f"http://purl.obolibrary.org/obo/UBERON_{uberon}",ul)]]

def section_rows():
    labels=("Longitudinal eccentric renal arterial stenosis","Coronal calculus and precalculous dilatation",
            "Axial encapsulated serous cyst and displaced host")
    reasons=("Exact longitudinal plane; vessel curves out of plane before both physical ends",
             "Exact coronal plane; curved outer route leaves a bounded lumen with a retained calculus island",
             "Exact axial plane isolates the closed serous-fluid compartment")
    for (key,plane,index),label,reason in zip(SECTIONS,labels,reasons):
        yield key,plane,index,label,reason,key

def overlay_n3():
    joined=", ".join(f"<{c}>" for c in CAVITIES)
    rows=[rdf_header(),
          f'<{ASSET_IRI}> a a:AdultClinicalPathologyComparison ; a:atlasJob "{JOB}" ; a:lumenCavity {joined} ; a:wallSurface <{WALL}> ; '
          f'a:coordinateFrame "left, superior, anterior; metres; registered comparison layout" ; '
          f'dct:creator "Timothy Charles Holborn" ; dct:rights "{RIGHTS}" ; dct:license <{LICENSE_IRI}> .',
          f'<{WALL}> a a:RegisteredTeachingTissue ; a:partOf <{ASSET_IRI}> .']
    for name,fma,fl,uberon,ul in REFERENCES:
        rows.append(f'{local(name)} rdfs:label "{ul}" ; a:partOf <{WALL}> ; '
                    f'a:fmaClass <http://purl.org/sig/ont/fma/fma{fma}> ; '
                    f'a:uberonClass <http://purl.obolibrary.org/obo/UBERON_{uberon}> .')
    parents=["renal-artery","common-bile-duct","serous-cyst-capsule"]
    for j,parent in enumerate(parents):
        rows.append(f'<{CAVITIES[j]}> a a:LocalPathologyLumen ; a:partOf {local(parent)} ; fma:contained_in {local(parent)} ; '
                    f'a:rigParent {local("pathological-comparison-root")} ; '
                    f'a:memberKey "outputs/registered-sources/{FRAGMENTS[j]}.10d" .')
    rows.extend([
        f'{local("renal-artery")} a:pattern "eccentric intimal inward relief with composite wall" ; '
        f'a:pathology {local("eccentric-renal-arterial-stenosis")} ; a:hasControl {local("renal-artery-unstenosed-control")} .',
        f'{local("eccentric-renal-arterial-stenosis")} a a:ArterialPlaqueTeachingGeometry ; a:restricts <{CAVITIES[0]}> .',
        f'{local("common-bile-duct")} a:pathology {local("choledocholithiasis")} .',
        f'{local("choledocholithiasis")} a a:CalculousDuctObstruction ; a:hasCalculus {local("common-bile-duct-calculus")} ; '
        f'a:causesDilatationOf <{CAVITIES[1]}> ; a:partialObstruction true .',
        f'{local("common-bile-duct-calculus")} a a:IntraluminalCalculus ; fma:contained_in {local("common-bile-duct")} .',
        f'{local("serous-cyst-capsule")} a a:EncapsulatedCystBenign ; a:partOf {local("renal-cortical-host")} ; '
        f'a:pathologyRegime "encapsulated_cyst_benign" ; a:isEncapsulated true ; a:boundaryBehavior "displace_only" ; '
        f'a:tissueInteraction "static displacement geometry" ; a:hasControl {local("renal-cortical-host-control")} .',
        f'{local("pathological-comparison-root")} a a:StaticComparisonRig ; a:partOf <{ASSET_IRI}> .',
    ])
    for key,plane,index,label,reason,roster in section_rows():
        rows.append(f'{local("section-"+key)} a a:NamedSection ; a:partOf <{ASSET_IRI}> ; a:sectionKey "{key}" ; '
                    f'a:rosterSection "{roster}" ; a:displayLabel "{label}" ; a:plane "{",".join(map(fmt,plane))}" ; '
                    f'a:offsetM "{fmt(plane[3])}" ; a:planeAngleDegrees "0" ; a:planeReason "{reason}" ; '
                    f'a:sectionLumen <{CAVITIES[index]}> .')
    for url in SOURCES:
        rows.append(f'<{ASSET_IRI}> dct:source <{url}> .')
    return expand_anatomy_terms("\n".join(rows)+"\n")

def overlay_shacl():
    return rdf_header()+'''a:ComparisonShape a sh:NodeShape ; sh:targetClass a:AdultClinicalPathologyComparison ; sh:property a:ThreeLumens .
a:ThreeLumens a sh:PropertyShape ; sh:path a:lumenCavity ; sh:minCount 3 ; sh:maxCount 3 ; sh:nodeKind sh:IRI .
a:CystShape a sh:NodeShape ; sh:targetClass a:EncapsulatedCystBenign ; sh:property a:ClosedCapsule, a:DisplacementOnly .
a:ClosedCapsule a sh:PropertyShape ; sh:path a:isEncapsulated ; sh:hasValue true ; sh:minCount 1 ; sh:maxCount 1 .
a:DisplacementOnly a sh:PropertyShape ; sh:path a:boundaryBehavior ; sh:hasValue "displace_only" ; sh:minCount 1 ; sh:maxCount 1 .
a:SectionShape a sh:NodeShape ; sh:targetClass a:NamedSection ; sh:property a:SectionLumen .
a:SectionLumen a sh:PropertyShape ; sh:path a:sectionLumen ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI .
'''

def overlay_shex():
    return HEADER+f'''PREFIX a: <{NS}>
PREFIX xsd: <http://www.w3.org/2001/XMLSchema#>
<Comparison> {{ a:lumenCavity @<LocalCavity> {{3}} }}
<LocalCavity> {{ a:partOf IRI ; a:rigParent IRI ; a:memberKey xsd:string }}
<Capsule> {{ a:isEncapsulated [true] ; a:boundaryBehavior ["displace_only"] }}
<Section> {{ a:sectionKey xsd:string ; a:sectionLumen @<LocalCavity> }}
'''

def overlay_rules():
    return rdf_header()+'''{ ?part a:partOf ?parent . ?parent a:partOf ?ancestor . }
=> { ?part a:partOf ?ancestor . } .
{ ?cyst a:isEncapsulated true . ?cyst a:boundaryBehavior "displace_only" . }
=> { ?cyst a:permitsInvasion false . } .
'''

def overlay_manifest():
    lines=[]
    for key,plane,index,label,reason,roster in section_rows():
        lines.extend([f"  - key: {key}",f"    rosterSection: {roster}",f"    displayLabel: {label}",
                      f"    plane: {json.dumps(plane)}",f"    offsetM: {plane[3]}", "    angleDegrees: 0",
                      f"    reason: {json.dumps(reason)}",f'    cavity: "{CAVITIES[index]}"'])
    return HEADER+f"""schema: yaml-ld-q42/v2
assetId: "{ASSET_IRI}"
asset_id: "{ASSET_IRI}"
jobId: {JOB}
type: AdultClinicalPathologyComparison
status: engineering-candidate
qualityProfile: production16
frame:
  unit: metre
  axes: [left, superior, anterior]
  registration: side-by-side comparison layout, enlarged teaching calibre
cystRegime:
  isEncapsulated: true
  boundaryBehavior: displace_only
  behaviorEvidence: registered static geometric displacement versus control
asset:
  geometry: {SLUG}.10d
  field: {SLUG}.sdfb
  semantics: semantics/{SLUG}.q42
hmc:
  geometry: outputs/{SLUG}.10d
  field: outputs/{SLUG}.sdfb
  semanticVault: outputs/semantics/{SLUG}.q42
  sections: outputs/sections
sections:
{chr(10).join(lines)}
strata:
  L0: Native signed tissue, calculus and cavity interfaces
  L1: Static comparison-root SKL2 registration of all three cavities
  L2: Static geometric displacement, without a dynamic tissue solver
  L3: Outside teaching scope
  L4: Composite arterial wall, biliary lumen and encapsulated renal cortical specimen
  L5: Outside teaching scope
  L6: L6QuantumPhysics
  L6QuantumPhysics: Outside teaching scope
rights:
  copyright: {RIGHTS}
  license: {LICENSE}
  licenseIri: {LICENSE_IRI}
"""

def overlay_species():
    return HEADER+"""# Adult clinical pathology comparison

This enlarged schematic compares three separate dissected teaching specimens in one
coordinate frame. The arrangement does not depict three findings in one person or
an in-body spatial relationship. Calibres and lesion measurements describe the
model and carry no diagnostic classification.

The arterial section shows an eccentric intimal surface projecting into the
lumen and distorting the common intimal-medial wall geometry, with continuity
through the remaining lumen. The unstenosed control shares the registered
centerline, tessellation and reference stations. The wall is composite.
Individual histological strata and plaque composition are outside scope.

The separate biliary specimen has a calculus physically retained within the
common bile duct. The stone consumes part of the available area; bile has a
residual route. The upstream lumen is dilated relative to the downstream crop.
The exact coronal plane includes the stone as a solid island in the lumen.
The modeled stone is a geometric calculus, without composition or transport
simulation.

A closed simple serous cyst cavity lies within a displaced renal cortical
teaching specimen. Its fluid boundary remains encapsulated within surrounding
tissue. The paired unexpanded model has the same frame and sampled stations;
the displacement measurement compares the two authored shapes. The static
boundary policy is displace_only. There is no pressure solve, growth simulation,
histological capsule sublayer or inference about individual patients.

## Evidence

- [Angioscopic report with eccentric renal arterial plaque](https://pmc.ncbi.nlm.nih.gov/articles/PMC6281555/).
- [Renal atherosclerotic plaque study with minimum and reference lumen sections](https://pmc.ncbi.nlm.nih.gov/articles/PMC3228616/).
- [ERCP cohort on common bile duct stones and dilation](https://pmc.ncbi.nlm.nih.gov/articles/PMC10963047/).
- [Reported cortical simple cyst deformation of adjacent parenchyma](https://pmc.ncbi.nlm.nih.gov/articles/PMC12246638/).
"""


def prepare_overlay(ontology):
    folder=package_dir()
    folder.mkdir(exist_ok=True)
    documents={"element.n3":overlay_n3(),"element.shacl.ttl":overlay_shacl(),"element.shex":overlay_shex(),
               "partonomy-rules.n3":overlay_rules(),"authorship.n3":overlay_authorship(),
               "rights/authorship.n3":overlay_authorship(),"manifest.q42.yaml":overlay_manifest(),"species.md":overlay_species()}
    for name,doc in documents.items():
        write_text(folder/name,doc)
    write_json(folder/"source-register.json",licensed(synth=pin(SYNTH), ontologyReadback=ontology,
                  evidence=list(SOURCES), geometryProbe=pin(HERE/"geometry-probe-b/export/anatomy.10d")))
    p,f,l = f"<{NS}sectionKey>",f"<{NS}sectionLumen>",f"<{NS}plane>"
    query=f"SELECT ?section ?name ?lumen ?plane WHERE {{ ?section {p} ?name . ?section {f} ?lumen . ?section {l} ?plane . }}"
    graphs=[]
    for base in ("element",SLUG):
        vault=folder/f"{base}.q42"
        if not vault.exists():
            native(folder,["compile","--source",folder/"element.n3","--out",vault,"--format","n3"],folder/f"{base}-compile.log")
        sections=sparql_read(folder,vault,query)
        assert sorted((row["?name"],row["?lumen"].strip("<>")) for row in sections)==sorted(
            (key,CAVITIES[index]) for key,_,index,*_ in section_rows()),sections
        facts=sorted(sparql_read(folder,vault,"SELECT ?s ?p ?o WHERE { ?s ?p ?o }"),key=lambda row:json.dumps(row,sort_keys=True))
        graphs.append(dict(vault=pin(vault),sections=sections,tripleReadback=facts))
    assert graphs[0]["tripleReadback"]==graphs[1]["tripleReadback"]
    write_json(folder/"semantic-parity.json",licensed(parity=True,byteEqual=sha(folder/"element.q42")==sha(folder/f"{SLUG}.q42"),
               tripleCount=len(graphs[0]["tripleReadback"]), namedSectionQuery=query,graphs=graphs))

if __name__=="__main__" and "--semantics" in sys.argv:
    prepare_overlay(confirm_identity())

CHOICES=("signed-refined-b","signed-refined-b","signed-refined-b")

def selected_sources():
    return [HERE/attempt/fragment/"export" for attempt,fragment in zip(CHOICES,FRAGMENTS)]

def proper_paths(lattice):
    routes={
        "arterial-through-stenotic-throat":[(-69,-41,-23),(-69,-39,-23),(-67,-31,-22),(-63,-26,-21),
                                           (-58,-21,-19),(-55,-16,-18),(-54,-12,-18),(-54,-8,-18),
                                           (-54,-4,-18),(-55,0,-19),(-56,5,-20),(-57,10,-21),
                                           (-62,16,-22),(-67,22,-23),(-69,31,-24),(-69,32,-24)],
        "biliary-patent-bypass":[(-2,-38,-1),(-2,-36,0),(-1,-27,6),(-1,-23,12),(0,-19,16),
                                 (-4.8,-15,17.4),(-6.0,-12,18.0),(-6.1,-9,18.2),(-3.8,-5,18.4),
                                 (1,-.1,19),(3,4,19.5),(5,10,20),(7,16,18.5),
                                 (8,22,14),(9,27,8),(9,32,2),(9,37,-1)],
    }
    output={}
    for key,route in routes.items():
        sample=[]
        for a,b in zip(route,route[1:]):
            count=math.ceil(math.dist(a,b)/.18)
            sample.extend(tuple(x+(y-x)*i/count for x,y in zip(a,b)) for i in range(count))
        sample.append(route[-1])
        measured=[(p,sample_tetra(lattice,p)) for p in sample]
        drops=[(p,d) for p,d in measured if d is None or d<=0]
        output[key]=dict(sampleCount=len(measured),minimumPositiveM=min(d for _,d in measured if d is not None),
                         dropped=drops,completePositive=not drops)
    return output

def closed_cyst(lattice):
    origin,spacing,shape,_,distance=lattice
    seed=tuple(round((x*.001-o)/d) for x,o,d in zip((60,50,-23),origin,spacing))
    assert distance(seed)>0
    neighbors=[tuple(a*sgn for a in step) for step in product((0,1),repeat=3) if any(step) for sgn in (-1,1)]
    queue=[seed]
    seen={seed}
    while queue:
        cell=queue.pop()
        if any(v<=0 or v>=n-1 for v,n in zip(cell,shape)):
            raise ValueError("Positive cyst SDFB samples escape to lattice boundary")
        for direction in neighbors:
            advanced=tuple(x+d for x,d in zip(cell,direction))
            if advanced not in seen and distance(advanced)>0:
                seen.add(advanced)
                queue.append(advanced)
    return dict(seed=seed,positiveSampleCount=len(seen),adjacency=14,boundaryReached=False)

def field_probe(index):
    path=selected_sources()[index]/"wall-source.sdfb"
    lattice=field_lattice(path)
    key,plane,_=SECTIONS[index]
    apertures=native_plane_apertures(lattice,plane)
    try:
        closure=closed_cyst(lattice)
    except ValueError:
        if index!=1:
            raise
        closure={"boundaryReached":True,"offTarget":"Local duct cut field has no nominated cyst authority"}
    record=licensed(field=pin(path),spacingM=lattice[1],dimensions=lattice[2],refinementLevel=lattice[3],
                 sections={key:apertures},positivePaths=proper_paths(lattice),cystBoundary=closure)
    write_json(package_dir()/f"native-field-metrology-{index}.json",record)
    print(key,apertures,record["cystBoundary"],{k:(v["minimumPositiveM"],len(v["dropped"])) for k,v in record["positivePaths"].items()})

def section_area(surface,y):
    return cut_contours(surface,[0.,1.,0.,-y*.001])

def centered_ray_xz(surface,y,world_x,world_z,direction):
    hits=[]
    for tri in surface:
        section=[]
        for a,b in zip(tri,tri[1:]+tri[:1]):
            if (a[1]<y*.001)==(b[1]<y*.001):
                continue
            t=(y*.001-a[1])/(b[1]-a[1])
            section.append(((a[0]+(b[0]-a[0])*t)*1000-world_x,(a[2]+(b[2]-a[2])*t)*1000-world_z))
        if len(section)!=2:
            continue
        a,b=section
        slope=lambda p:direction[0]*p[1]-direction[1]*p[0]
        d,e=slope(a),slope(b)
        if d*e<0:
            t=d/(d-e)
            x,z=[p+(q-p)*t for p,q in zip(a,b)]
            r=x*direction[0]+z*direction[1]
            if r>0:
                hits.append(r)
    return sorted(hits)

def lesion_metrology(leaf):
    surface=mesh_surface(leaf)
    exp=HERE/"registered-controls-b/export"
    controls={p.stem:mesh_surface(p) for p in exp.glob("*.10d")}
    samples=[]
    for y in (-31,-20,-12,-8,-4,0,6,14,27.1):
        control=section_area(controls["arterial-normal-reference"],y)["loops"][0]
        residual=[r for r in section_area(surface,y)["cavities"] if r["centroidM"][0]<-.03][0]
        samples.append(dict(stationYM=y*.001,normalAreaMm2=control["areaMm2"],residualAreaMm2=residual["areaMm2"],
                            fractionalAreaLoss=1-residual["areaMm2"]/control["areaMm2"],
                            baselineCentroidMm=[c*1000 for c in control["centroidM"]],
                            lesionCentroidMm=[c*1000 for c in residual["centroidM"]]))
    biliary=[]
    for y in (-31,-22,-14,-11,-8,-2,7,13,22):
        rings=[r for r in section_area(surface,y)["loops"] if abs(r["centroidM"][0])<.030]
        gross=next(r["areaMm2"] for r in rings if r["nestingDepth"]==1)
        stone=sum(r["areaMm2"] for r in rings if r["nestingDepth"]==2)
        biliary.append(dict(stationYM=y*.001,grossLumenAreaMm2=gross,stoneAreaMm2=stone,
                          patentAreaMm2=gross-stone,occludedAreaFraction=stone/gross))
    radial=[]
    for y in (43,46,49,50,53,56,58):
        for angle in (0,.3,.51,.75,1.1):
            direction=(cos(angle),-sin(angle))
            baseline=centered_ray_xz(controls["unexpanded-host-control"],y,54,-20,direction)[-1]
            displaced=centered_ray_xz(controls["displaced-host-envelope"],y,54,-20,direction)[-1]
            same_source=centered_ray_xz(surface,y,54,-20,direction)[-1]
            assert abs(displaced-same_source)<.09,(y,angle,displaced,same_source)
            radial.append(dict(stationYM=y*.001,angleRad=angle,baselineRadiusMm=baseline,
                               displacedRadiusMm=displaced,outwardShiftMm=displaced-baseline))
    assert max(r["fractionalAreaLoss"] for r in samples)>.55
    assert max(r["occludedAreaFraction"] for r in biliary)>.28
    assert biliary[6]["grossLumenAreaMm2"]>3*biliary[0]["grossLumenAreaMm2"]
    assert max(r["outwardShiftMm"] for r in radial)>5
    cyst=section_area(surface,50)
    radial_clearances=[]
    for y in range(36,66):
        slab=[t for t in surface if max(v[1] for v in t)>=y*.001>=min(v[1] for v in t)]
        for k in range(20):
            angle=k*pi/10
            radii=centered_ray_xz(slab,y,59,-23,(cos(angle),sin(angle)))
            if len(radii)==2:
                radial_clearances.append(dict(stationYM=y*.001,angleRad=angle,fluidBoundaryMm=radii[0],
                                              tissueExteriorMm=radii[1],radialClearanceMm=radii[1]-radii[0]))
    wall_clearance=min(radial_clearances,key=lambda row:row["radialClearanceMm"])
    assert wall_clearance["radialClearanceMm"]>2.
    return licensed(arteryTransverseProfiles=samples,biliaryTransverseProfiles=biliary,
                    cystAxialSection=cyst,cystHostDisplacement=radial,
                    cystSampledMinimumRadialWall=wall_clearance, sampledRadialClearanceCount=len(radial_clearances),
                    controls={p.stem:pin(p) for p in exp.glob("*.10d")})

if __name__=="__main__" and "--field" in sys.argv:
    field_probe(int(sys.argv[-1]))


def produce_overlay():
    folder=package_dir()
    export=folder/"export"
    hmc=folder/f"{SLUG}.hmc"
    leaf,field=export/f"{SLUG}.10d",export/f"{SLUG}.sdfb"
    if hmc.is_file():
        return identity_from_10d(leaf),leaf,field,hmc
    bindings=[]
    def retain(member,kind,path):
        bindings.append((f"input-{len(bindings)}",kind,member,path))
    sources=selected_sources()
    for name,kind in [("element.n3","n3"),("element.q42","q42"),(f"{SLUG}.q42","q42"),
                      ("element.shacl.ttl","ttl"),("element.shex","text"),("partonomy-rules.n3","n3"),
                      ("authorship.n3","n3"),("manifest.q42.yaml","yaml"),("species.md","text")]:
        retain(f"semantics/{name}",kind,folder/name)
    retain("source-register.json","json",folder/"source-register.json")
    retain(f"{SLUG}.10d","10d",sources[0]/leaf.name)
    retain(f"{SLUG}.sdfb","sdfb",sources[0]/field.name)
    retain("authoring/author.py","text",HERE/"author.py")
    for path,fragment,(key,_,_) in zip(sources,FRAGMENTS,SECTIONS):
        retain(f"registered-sources/{fragment}.10d","10d",path/"wall-source.10d")
        retain(f"registered-sources/{fragment}.sdfb","sdfb",path/"wall-source.sdfb")
        retain(f"sections/{key}.json","json",path/"sections"/f"{key}.json")
        retain(f"authoring/{fragment}.vibe","vibe",path.parent/"source.vibe")
    detail=HERE/"registered-controls-b"
    retain("authoring/detail-source.vibe","vibe",detail/"source.vibe")
    for path in sorted((detail/"export").glob("*.10d")):
        retain(f"registered-details/{path.name}","10d",path)
    main_source=folder/"source.vibe"
    rows=[f'{{key: "{member}", kind: "{kind}", input: "{key}"}}' for key,kind,member,_ in bindings]
    write_text(main_source,HEADER.replace("# ","// ")+"let mut asset = {files: [\n"+",\n".join(rows)+"\n]};\n")
    preflight(main_source.read_text(encoding="utf-8"))
    args=["produce","--profile","files","--quality-profile","production16",
          "--source",main_source,"--out",hmc,"--export-dir",export,"--present",folder/f"{SLUG}.html"]
    for key,kind,_,source in bindings:
        assert source.is_file(),source
        args.extend(["--input",key,kind,source])
    native(folder,args,folder/"native-produce.log")
    return identity_from_10d(leaf),leaf,field,hmc


def verify_skl2_cavity_children(leaf):
    data=section_bytes(leaf,16)
    cbld=section_bytes(leaf,8)
    version,_,count=unpack_from("<HHH",data,4)
    assert data[:4]==b"SKL2" and version==2 and count==4
    rows=[]
    for iri,parent in [(ASSET_IRI+"#pathological-comparison-root",65535),*((iri,0) for iri in CAVITIES)]:
        digest=0xcbf29ce484222325
        for value in iri.encode("utf-8"):
            digest=((digest^value)*0x100000001b3)&0xffffffffffffffff
        digest&=0x0fffffffffffffff
        offsets=[i for i in range(32,len(data)-7) if data[i:i+8]==digest.to_bytes(8,"little")]
        assert len(offsets)==1 and iri.encode("utf-8") in cbld,(iri,offsets)
        actual=unpack_from("<H",data,offsets[0]+8)[0]
        assert actual==parent,(iri,actual)
        rows.append(dict(iri=iri,parent=actual,descriptorOffset=offsets[0],jointIdHex=f"{digest:016x}"))
    return dict(nativeJointCount=count,descriptors=rows,passConfirmed=True)

def cavity_iri_gate(leaf,run):
    expected_mesh=sha256(section_bytes(leaf,1)).hexdigest()
    surface=mesh_surface(leaf)
    matches=[]
    for key,plane,index,label,reason,roster in section_rows():
        fragment=FRAGMENTS[index]
        registered=run/"export/registered-sources"/(fragment+".10d")
        field=run/"export/registered-sources"/(fragment+".sdfb")
        descriptor=run/"export/sections"/(key+".json")
        desc=json.loads(descriptor.read_text(encoding="utf-8"))
        assert {g["iri"] for g in desc["pick_groups"] if g["surface_region"]==2}=={CAVITIES[index]}
        assert desc["source_sha256"]==sha(registered)==sha(selected_sources()[index]/"wall-source.10d")
        assert desc["cut_wall_triangles"]>=200 and desc["lumen_triangles"]>=350,desc
        assert section_bytes(registered,24)==field.read_bytes()
        assert sha256(section_bytes(registered,1)).hexdigest()==expected_mesh
        contours=cut_contours(surface,plane)
        gross=next(r for r in contours["loops"] if r["nestingDepth"]==1)
        islands=[r for r in contours["loops"] if r["nestingDepth"]==2]
        assert len(islands)==(1 if index==1 else 0)
        gross_area=gross["areaMm2"]
        solid_area=sum(r["areaMm2"] for r in islands)
        net=gross_area-solid_area
        centroid=[(gross_area*gross["centroidM"][k]-sum(r["areaMm2"]*r["centroidM"][k] for r in islands))*1000/net
                  for k in range(3)]
        metrology=json.loads((run/f"native-field-metrology-{index}.json").read_text(encoding="utf-8"))
        apertures=metrology["sections"][key]
        assert len(apertures)==1 and len(contours["cavities"])==1,(key,apertures,contours)
        aperture=apertures[0]
        assert math.dist(centroid,aperture["centroidMm"])<2.3,(key,centroid,aperture)
        assert abs(net-aperture["areaMm2"])/net<.11,(key,net,aperture)
        if index!=1:
            assert not metrology["cystBoundary"]["boundaryReached"]
        matches.append(dict(key=key,plane=plane,rosterSection=roster,displayLabel=label,reason=reason,
                            angleDegrees=0,offsetM=plane[3],source=pin(registered),field=pin(field),
                            descriptor=pin(descriptor),lumenIri=CAVITIES[index],wallTriangles=desc["cut_wall_triangles"],
                            lumenTriangles=desc["lumen_triangles"],contours=contours,signedAperture=aperture,
                            meshPositiveNetAreaMm2=net,meshPositiveCentroidMm=centroid,retainedSolidAreaMm2=solid_area))
    return dict(commonWallMeshSha256=expected_mesh,sections=matches,rig=verify_skl2_cavity_children(leaf),passConfirmed=True)

def write_handoff(meta,leaf,field,hmc,match,strict,preview,verify_log,gate,receipt):
    run=package_dir()
    artifacts=[HERE/"author.py",leaf,field,hmc,strict,verify_log,receipt,
               HERE/"geometry-probe-b/source.vibe",HERE/"geometry-probe-b/topology.json",
               HERE/"geometry-probe-b/export/anatomy.10d",HERE/"geometry-probe-b/export/triangle-crossings.json",
               HERE/"registered-controls-b/source.vibe"]
    artifacts.extend(run/name for name in ["element.n3","element.q42",f"{SLUG}.q42","element.shacl.ttl",
                                           "element.shex","authorship.n3","partonomy-rules.n3","manifest.q42.yaml",
                                           "species.md","semantic-parity.json","source-register.json","source.vibe",
                                           "native-model-validation.json","model-parameter-ledger.json"])
    artifacts.append(run/"lesion-metrology.json")
    artifacts.extend(run/f"native-field-metrology-{i}.json" for i in range(3))
    artifacts.extend(sorted(preview.glob("*-view-assumed.png")))
    artifacts.extend(sorted((HERE/"registered-controls-b").glob("*/*-view-assumed.png")))
    artifacts.extend(sorted((run/"export/registered-details").glob("*.10d")))
    artifacts.extend(source.parent/"source.vibe" for source in selected_sources())
    for s in gate["sections"]:
        artifacts.extend(Path(s[k]["path"]) for k in ("source","field","descriptor"))
    handoff=licensed(job=JOB,assetId=ASSET_IRI,producer=PRODUCER,candidateRun=RUN,
        sourceMemberKey=f"outputs/{SLUG}.10d",fieldMemberKey=f"outputs/{SLUG}.sdfb",
        hmc=pin(hmc),strictHmc=pin(strict),reopenMatch=match,primary10D=meta,
        reviewedScope=[
            "Distinct native models show a patent eccentric renal arterial stenosis, partial CBD obstruction by a physically separate calculus with upstream dilation, and a closed serous cyst in a displaced renal cortical tissue specimen.",
            "The original longitudinal arterial, coronal calculous duct, and axial cyst planes isolate one bounded positive local compartment each. The coronal view retains a separate solid stone island. Curved arterial and duct end crops lie outside their exact local section planes.",
            "Measured sections give stenotic residual area against matched unstenosed control, retained solid stone against gross CBD lumen, upstream and downstream dilation ratio, and static outward host radial difference versus the matched unexpanded control.",
            "Native signed tetrahedral metrology locates each picked region. Positive paths traverse the stenotic throat and pass to the side of the calculus. The cyst remains isolated under the 14-edge native lattice adjacency.",
            "All fields use bit-identical native wall MESH bytes and their descriptors bind exact native .10d SHA-256. All three cavity IRIs physically join native CBLD lexicon terms to SKL2 child descriptors. The native runtime reopens HMCs byte for byte."
        ],
        openScope=[
            "Schematic enlarged representative dissection geometry. No patient morphology, histological segmentation, plaque or calculus chemistry, or diagnostic cutoffs are asserted.",
            "The cyst policy is a static geometric displacement demonstration against a registered control. No pressure, tissue growth, clinical physiology or reactive solver simulation.",
            "Static SKL2 anchors support native identity and topology. The native HumanAnatomy validator reports ShEx scope as zero evaluated nodes.",
            "The duct-refined secondary field is used only for its nominated coronal aperture. Off-plane cyst topology is governed by the primary and cyst-refined fields."
        ],
        verification=pin(receipt),cuts=gate["sections"],cavityIriGate=gate,artifacts=[pin(p) for p in dict.fromkeys(artifacts)])
    write_json(HERE/"producer-handoff.json",handoff)

def finish():
    run=package_dir()
    meta,leaf,field,hmc=produce_overlay()
    match,strict=reopen_overlay()
    preview=preview_overlay()
    verify_log=run/"native-verify.log"
    validation=run/"native-model-validation.json"
    if not verify_log.exists():
        verify_overlay()
    if not validation.exists():
        validate_overlay(leaf)
    state=json.loads(validation.read_text(encoding="utf-8"))["response"]["result"]["structuredContent"]
    assert state["status"]=="pass" and state["shacl_extension_validation"]["conforms"],state
    assert state["container_10d_inspection"]["crc32c_valid"]
    for flag in ("has_holo","has_sdfb","has_cbld","has_skl2","inline_mesh"):
        assert meta[flag]
    assert not meta["has_aref"] and meta["mesh_triangle_count"]>=4500
    assert section_bytes(leaf,24)==field.read_bytes()
    for member,path in [(f"outputs/{SLUG}.10d",leaf),(f"outputs/{SLUG}.sdfb",field)]:
        assert member.encode("utf-8") in hmc.read_bytes()
        assert sha(path)==sha(run/"strict/export"/path.name)
    assert len(list(preview.glob("*-view-assumed.png")))==3
    topology=topology_probe(leaf)
    assert topology["pass"],topology
    metrics=lesion_metrology(leaf)
    metrology=run/"lesion-metrology.json"
    write_json(metrology,metrics)
    gate=cavity_iri_gate(leaf,run)
    arterial=json.loads((run/"native-field-metrology-0.json").read_text(encoding="utf-8"))["positivePaths"]
    biliary=json.loads((run/"native-field-metrology-1.json").read_text(encoding="utf-8"))["positivePaths"]
    assert arterial["arterial-through-stenotic-throat"]["completePositive"],arterial
    assert biliary["biliary-patent-bypass"]["completePositive"],biliary
    receipt=run/"verification.json"
    write_json(receipt,licensed(primary=meta,reopenMatch=match,strictReplay=pin(strict),topology=topology,
                               nativeValidation=pin(validation),lesionMetrology=pin(metrology),cavityIriGate=gate))
    write_handoff(meta,leaf,field,hmc,match,strict,preview,verify_log,gate,receipt)

if __name__=="__main__" and "--pack" in sys.argv:
    meta,leaf,field,hmc=produce_overlay()
    reopen_overlay()
    preview_overlay()
    verify_overlay()
    validate_overlay(leaf)

if __name__=="__main__" and "--finish" in sys.argv:
    finish()





