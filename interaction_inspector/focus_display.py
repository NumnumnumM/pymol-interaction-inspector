"""Atom-free, element-colored contact geometry and camera-facing annotations."""

from collections import defaultdict
from functools import wraps
from math import ceil, sqrt, tan, radians
from typing import NamedTuple

from pymol import cgo, cmd
from pymol.constants import repmasks

from .structure_guard import _pause_undo
from . import residue_scene
from .bond_geometry import draw_bond
from .label_text import measure, append_text, text_backend

_NATIVE_GET_MODEL = cmd.get_model


class _FocusAtom(NamedTuple):
    index: int
    segi: str
    chain: str
    resi: str
    resn: str
    name: str
    symbol: str
    alt: str
    coord: list


def _read_focus_atoms(selection, state, *, include_bonds=False):
    """Read focused residue atoms/bonds via C columnar APIs with get_model fallback."""
    if cmd.get_model is _NATIVE_GET_MODEL and hasattr(cmd, "get_coords") and (not include_bonds or hasattr(cmd, "get_bonds")):
        records = []
        cmd.iterate_state(
            state, selection,
            "records.append((index,segi,chain,resi,resn,name,elem,alt))",
            space={"records": records},
        )
        if not records:
            return [], []
        coords = cmd.get_coords(selection, state)
        if coords is not None and len(coords) == len(records):
            atoms = [_FocusAtom(*rec, coord) for rec, coord in zip(records, coords.tolist())]
            bonds = list(cmd.get_bonds(selection, state) or ()) if include_bonds else []
            return atoms, bonds
    model = cmd.get_model(selection, state)
    bonds = [(bond.index[0], bond.index[1], bond.order) for bond in model.bond] if include_bonds else []
    return list(model.atom), bonds


SIDE_COLORS = {"A": (1.0, .69, .34), "B": (.31, .83, .72)}
ELEMENT_COLORS = {
    "N": (.22, .43, 1.0), "O": (.96, .25, .25), "S": (.98, .84, .20),
    "P": (1.0, .50, .13), "F": (.40, .85, .45), "CL": (.28, .80, .30),
    "BR": (.68, .27, .18), "I": (.65, .40, .83),
}
_MEANINGS = {
    "hbond": "D-A", "hydrophobic": "Nearest atoms", "salt_bridge": "Charge centers",
    "pi_stacking": "Ring centers", "cation_pi": "Cation-ring",
    "halogen_bond": "X-Y", "metal_coordination": "M-L",
}
def _native_radii(scene):
    """Read existing native sticks; add no settings or styles to source atoms."""
    radii = {}
    if scene.scope not in cmd.get_names("selections"):
        return radii
    defaults = {obj: cmd.get_setting_float("stick_radius", obj)
                for obj in cmd.get_object_list("%"+scene.scope)}
    def record(obj, index, rank, segi, chain, resi, resn, name, alt, reps, radius):
        key = (obj, rank, segi, chain, resi, resn, name, alt)
        if reps & repmasks["sticks"] and residue_scene._original_sticks.get(key) is not False:
            value = defaults[obj] if radius is None else radius
            radii[obj,index] = max(0., abs(float(value)))
    cmd.iterate("%"+scene.scope, "record(model,index,rank,segi,chain,resi,resn,name,alt,reps,s.stick_radius)",
                space={"record":record})
    return radii


def _display_update(function):
    @wraps(function)
    def update(*args, **kwargs):
        with _pause_undo():
            return function(*args, **kwargs)
    return update


def _selection(obj, indices):
    quoted = obj.replace("\\", "\\\\").replace('"', '\\"')
    return '(model "{}" and index {})'.format(quoted, "+".join(map(str, indices)))


def _residue(atom):
    return atom.segi, atom.chain, atom.resi, atom.resn


def atom_color(element, side):
    """Only carbon carries target identity; heteroatoms retain element cues."""
    return SIDE_COLORS[side] if element.strip().upper() == "C" else ELEMENT_COLORS.get(
        element.strip().upper(), (.72, .72, .80))


def _dashes(graphics, start, end, candidate, radius, color):
    delta = [b-a for a, b in zip(start, end)]
    length = sqrt(sum(x*x for x in delta))
    if length < .0001:
        return
    count = max(1, ceil(length / (.29 if candidate else .42)))
    fraction = .40 if candidate else .64
    for i in range(count):
        lo, hi = (i+(1-fraction)/2)/count, (i+(1+fraction)/2)/count
        graphics.extend([cgo.CYLINDER, *(a+d*lo for a, d in zip(start, delta)),
                         *(a+d*hi for a, d in zip(start, delta)), radius, *color, *color])


def _camera():
    scale = cmd.get_setting_float("display_scale_factor")
    try:
        from pymol.gui import get_qtwindow
        window = get_qtwindow()
        surface = getattr(window, "pymolwidget", window)
        if surface is not None:
            scale = max(scale, float(surface.devicePixelRatioF()))
    except Exception:
        # Headless command-line sessions retain PyMOL's own display scale.
        pass
    return (tuple(cmd.get_view(4)), tuple(cmd.get_viewport(0)),
            cmd.get_setting_float("field_of_view"), cmd.get_setting_int("orthoscopic"),
            scale)


class _Projection:
    def __init__(self, camera):
        self.view, (self.width, self.height), fov, self.ortho, display_scale = camera
        self.focal = min(self.width, self.height) / (2*tan(radians(max(1., min(179., fov)))/2))
        # get_viewport reports physical pixels; use the host display scale.
        self.font_px = 12 * max(1., display_scale)
        self.margin = 8 * max(1., display_scale)
        self.front_z = self.view[11]

    def camera_point(self, point):
        delta = [p-o for p, o in zip(point, self.view[12:15])]
        return [self.view[9+i]+sum(delta[j]*self.view[3*j+i] for j in range(3)) for i in range(3)]

    def project_camera(self, xyz):
        scale = self.focal/max(.001, -self.view[11] if self.ortho else -xyz[2])
        return self.width/2+xyz[0]*scale, self.height/2-xyz[1]*scale

    def project(self, point):
        return self.project_camera(self.camera_point(point))

    def unproject(self, x, y, z=None):
        z = self.front_z if z is None else z
        scale = self.focal/max(.001, -self.view[11] if self.ortho else -z)
        cam = [(x-self.width/2)/scale, (self.height/2-y)/scale, z]
        return tuple(self.view[12+j]+sum(self.view[3*j+i]*(cam[i]-self.view[9+i])
                                        for i in range(3)) for j in range(3))


def _overlap(a, b):
    return max(0, min(a[0]+a[2], b[0]+b[2])-max(a[0], b[0])) * max(
        0, min(a[1]+a[3], b[1]+b[3])-max(a[1], b[1]))


class FocusDisplay:
    """Own deduplicated residue geometry and every selected contact's annotations."""
    @_display_update
    def __init__(self, result, index, scene, colors, context_graphics=None, indices=None):
        self.result, self.scene, self.colors = result, scene, colors
        requested = (index,) if indices is None else tuple(dict.fromkeys(indices))
        if not requested or any(not isinstance(i, int) or i < 0 or i >= len(result["interactions"]) for i in requested):
            raise ValueError("三维定位的接触记录无效。")
        if index not in requested:
            raise ValueError("当前接触不在所选残基对中。")
        self.index, self.indices = index, requested
        self.row = result["interactions"][index]
        self.rows = {i: result["interactions"][i] for i in requested}
        self.color = tuple(colors[self.row["type"]])
        self.radius = scene.radius
        self._kinds = set(scene.visible)
        self._allowed = {i for values in scene.row_indices.values() for i in values}
        self.geometry_name = cmd.get_unused_name(result["name"]+"_focus", alwaysnumber=0)
        self.measurement_name = cmd.get_unused_name(result["name"]+"_distance", alwaysnumber=0)
        self.annotation_name = cmd.get_unused_name(result["name"]+"_annotations", alwaysnumber=0)
        self.geometry, self.label_layout, self.bond_layout, self.line_rows = [], [], [], []
        self._all_bonds = []
        self.measurement_indices, self.displayed_indices = (), ()
        self.context_graphics = list(context_graphics or [])
        self._visible, self._closed = True, False
        self._layout_camera = self._pending_camera = None
        self._points, self._specs = [], []
        self._native_radii = _native_radii(scene)
        self._residue_geometry, self._residue_points, self._atom_geometry = {}, {}, {}
        self._row_residues = {}
        try:
            self._read_geometry()
            self._rebuild_selection()
        except BaseException:
            self.close()
            raise

    @staticmethod
    def _key(atom):
        return (atom["object"], atom.get("segi", ""), atom.get("chain", ""), atom["resi"], atom["resn"])

    def _read_geometry(self):
        result = self.result
        side_by_id = {}
        for row in self.rows.values():
            side_by_id.update((aid,"A") for aid in row["a_ids"])
            side_by_id.update((aid,"B") for aid in row["b_ids"])
            if row.get("water_id"):
                side_by_id[row["water_id"]] = "B"
        by_object = defaultdict(list)
        for aid, side in side_by_id.items():
            atom = result["atoms"][aid]
            by_object[atom["object"]].append((atom,side))
        self._sides = side_by_id
        for i,row in self.rows.items():
            ids = row["a_ids"]+row["b_ids"]+([row["water_id"]] if row.get("water_id") else [])
            self._row_residues[i] = {self._key(result["atoms"][aid]) for aid in ids}
        for obj, expected in by_object.items():
            if obj not in cmd.get_names("objects"):
                raise ValueError("分析来源对象已移除，请重新分析后定位。")
            state = result["object_states"][obj]
            part = _selection(obj, (a["index"] for a, _side in expected))
            part_atoms, _ = _read_focus_atoms(part, state, include_bonds=False)
            current = {a.index: a for a in part_atoms}
            styles = {}
            for atom, side in expected:
                actual = current.get(atom["index"])
                if (not actual or any(getattr(actual,key) != atom[key] for key in ("chain","segi","resi","resn","name","alt"))
                    or any(abs(x-y) > .002 for x,y in zip(actual.coord,atom["coord"]))):
                    raise ValueError("原子标识或坐标已改变，请重新分析后定位。")
                styles[_residue(actual)] = side
            res_atoms, res_bonds = _read_focus_atoms("(byres {})".format(part), state, include_bonds=True)
            accepted = {a.index: a for a in res_atoms if _residue(a) in styles and (obj, a.index) in self.scene.heavy_indices}
            chunks, points, neighbors, radii = defaultdict(list), defaultdict(list), defaultdict(list), {}
            for i_first, i_second, _order in res_bonds:
                a, b = res_atoms[i_first], res_atoms[i_second]
                if a.index in accepted and b.index in accepted and _residue(a)==_residue(b):
                    neighbors[a.index].append(b)
                    neighbors[b.index].append(a)
            for atom in accepted.values():
                key = (obj,)+_residue(atom)
                points[key].append(tuple(atom.coord))
                color = atom_color(atom.symbol,styles[_residue(atom)])
                radius = max(.115,self._native_radii.get((obj,atom.index),0.)+.03)
                chunks[key].extend([cgo.COLOR,*color,cgo.SPHERE,*atom.coord,radius])
            for i_first, i_second, order in res_bonds:
                a, b = res_atoms[i_first], res_atoms[i_second]
                if a.index not in accepted or b.index not in accepted or _residue(a)!=_residue(b):
                    continue
                key = (obj,)+_residue(a)
                left,right = (atom_color(x.symbol,styles[_residue(x)]) for x in (a,b))
                radius = max(.12,self._native_radii.get((obj,a.index),0.)+.02,self._native_radii.get((obj,b.index),0.)+.02)
                adjacent = [(a.coord,n.coord) for n in neighbors[a.index] if n.index!=b.index]
                adjacent += [(b.coord,n.coord) for n in neighbors[b.index] if n.index!=a.index]
                drawing, metadata = draw_bond(a.coord,b.coord,order,radius,left,right,adjacent)
                chunks[key].extend(drawing)
                metadata.update(object=obj,atom_indices=(a.index,b.index),residue=key,source_order=order)
                self._all_bonds.append(metadata)
                for atom in (a,b):
                    radii[atom.index] = max(radius,radii.get(atom.index,0.))
            self._residue_geometry.update(chunks)
            self._residue_points.update(points)
            for atom, side in expected:
                color = atom_color(atom["elem"],side)
                radius = max(.235,radii.get(atom["index"],.12)+.03,self._native_radii.get((obj,atom["index"]),0.)+.05)
                self._atom_geometry[atom["id"]] = [cgo.COLOR,*color,cgo.SPHERE,*atom["coord"],radius]

    def _add_spec(self,text,anchor,color,role,indices=(),atom_ids=(),**metadata):
        self._specs.append(dict(text=text,anchor=tuple(anchor),color=tuple(color),role=role,
                                source_indices=tuple(indices),atom_ids=tuple(atom_ids),**metadata))

    def _build_specs(self):
        self._specs = []
        result = self.result
        residues = {}
        waters = {}
        for i in self.displayed_indices:
            row = self.rows[i]
            for side,key in (("A","a"),("B","b")):
                atom = result["atoms"][row[key+"_ids"][0]]
                identity = side,self._key(atom)
                if identity not in residues:
                    caption = atom["resn"]+" "+atom["resi"]
                    if atom["chain"]:
                        caption += " ("+atom["chain"]+")"
                    point = getattr(self.scene,"anchor_positions",{}).get(self._key(atom),row[key+"_point"])
                    residues[identity] = [caption,point,SIDE_COLORS[side],[],[]]
                residues[identity][3].append(i)
                residues[identity][4].extend(row[key+"_ids"])
            if row.get("water_id"):
                waters.setdefault(row["water_id"],[]).append(i)
        captions = [values[0] for values in residues.values()]
        for (side,_identity),(caption,point,color,indices,ids) in residues.items():
            if captions.count(caption)>1:
                caption = side+":"+caption
            self._add_spec(caption,point,color,"residue",indices,dict.fromkeys(ids))
        # Distances stay identifiable when several contacts of one pair coexist.
        for i in self.displayed_indices:
            row = self.rows[i]
            color = self.colors[row["type"]]
            if row.get("water_id"):
                for side,key in (("A","leg_a"),("B","leg_b")):
                    leg = row["geometry"][key]
                    text = "{:.2f} Å".format(leg["distance"])
                    endpoint = row["a_point" if side=="A" else "b_point"]
                    anchor = tuple((a+b)/2 for a,b in zip(endpoint,row["water_point"]))
                    self._add_spec(text,anchor,color,"distance",(i,),segment=(tuple(endpoint),tuple(row["water_point"])),
                                   interaction_type=row["type"],status=leg["status"],leg=key)
            else:
                text = "{:.2f} Å".format(row["distance"])
                self._add_spec(text,tuple((a+b)/2 for a,b in zip(row["a_point"],row["b_point"])),color,"distance",(i,),
                               segment=(tuple(row["a_point"]),tuple(row["b_point"])),
                               interaction_type=row["type"],status=row["status"],meaning=_MEANINGS[row["type"]])
        for aid,indices in waters.items():
            atom = result["atoms"][aid]
            self._add_spec("Ow",atom["coord"],self.colors["water_bridge"],"water",indices,(aid,))
        if not getattr(self.scene,"atom_labels",True):
            return
        tags = {}
        # Small groups (including salt groups) expose the exact CSV atom names.
        # Whole aromatic rings retain their residue caption instead of many tags.
        ordered = sorted(self.displayed_indices,key=lambda i:(i!=self.index,self.indices.index(i)))
        for i in ordered:
            row = self.rows[i]
            for side,key in (("A","a"),("B","b")):
                ids = row[key+"_ids"]
                ring = row["type"]=="pi_stacking" or (row["type"]=="cation_pi" and side!=row.get("cation_side"))
                if ring or len(ids)>3:
                    continue
                for aid in ids:
                    atom = result["atoms"][aid]
                    if aid not in tags and len(tags)<6:
                        name = atom["name"]+("."+atom["alt"] if atom.get("alt") else "")
                        tags[aid] = [name,atom["coord"],atom_color(atom["elem"],side),[],side]
                    if aid in tags:
                        tags[aid][3].append(i)
        captions = [values[0] for values in tags.values()]
        for aid,(caption,point,color,indices,side) in tags.items():
            if captions.count(caption)>1:
                caption = side+":"+caption
            self._add_spec(caption,point,color,"atom",indices,(aid,))

    def _rebuild_selection(self):
        self.displayed_indices = tuple(i for i in self.indices if i in self._allowed and self.rows[i]["type"] in self._kinds)
        required = set().union(*(self._row_residues[i] for i in self.displayed_indices)) if self.displayed_indices else set()
        self._points = [point for key in sorted(required) for point in self._residue_points.get(key,())]
        self._build_specs()
        self._create_measurement()
        self._redraw_geometry()
        self.refresh(force=True)

    def _create_measurement(self):
        from chempy import Atom
        from chempy.models import Indexed
        if self.measurement_name in cmd.get_names("objects"):
            cmd.delete(self.measurement_name)
        model,segments = Indexed(),[]
        for i in self.displayed_indices:
            row = self.rows[i]
            points = [row["a_point"],row["b_point"]]
            if row.get("water_id"):
                points.insert(1,row["water_point"])
            for first,second in zip(points,points[1:]):
                start = len(model.atom)
                for point in (first,second):
                    atom = Atom()
                    atom.name,atom.symbol,atom.coord = "P"+str(len(model.atom)),"C",list(point)
                    model.atom.append(atom)
                segments.append((start,start+1))
        helper = cmd.get_unused_name("_ia_measure_points",alwaysnumber=0)
        try:
            if segments:
                cmd.load_model(model,helper,state=self.result["state"],zoom=0,quiet=1)
                for first,second in segments:
                    cmd.distance(self.measurement_name,helper+" and name P"+str(first),helper+" and name P"+str(second),
                                 mode=4,state=self.result["state"],zoom=0,label=0,quiet=1)
            else:
                cmd.distance(self.measurement_name,"none","none",mode=4,zoom=0,label=0,quiet=1)
        finally:
            if helper in cmd.get_names("objects"):
                cmd.delete(helper)
        self.measurement_indices = self.displayed_indices
        cmd.set("static_singletons",0,self.measurement_name,quiet=1)
        cmd.set("dash_radius",self.radius*1.3,self.measurement_name,quiet=1)
        cmd.hide("everything",self.measurement_name)
        cmd.group(self.result["name"],self.measurement_name)

    def _redraw_geometry(self):
        required = set().union(*(self._row_residues[i] for i in self.displayed_indices)) if self.displayed_indices else set()
        self.bond_layout = [bond for bond in self._all_bonds if bond["residue"] in required]
        geometry = [value for key in sorted(required) for value in self._residue_geometry.get(key,())]
        ids = set()
        self.line_rows = []
        for i in self.displayed_indices:
            row = self.rows[i]
            ids.update(row["a_ids"]+row["b_ids"])
            if row.get("water_id"):
                ids.add(row["water_id"])
                for point,key in ((row["a_point"],"leg_a"),(row["b_point"],"leg_b")):
                    leg = row["geometry"][key]
                    _dashes(geometry,point,row["water_point"],leg["status"]=="candidate",self.radius,self.colors[row["type"]])
                    self.line_rows.append(dict(source_index=i,type=row["type"],status=leg["status"],start=tuple(point),
                                               end=tuple(row["water_point"]),leg=key))
            else:
                _dashes(geometry,row["a_point"],row["b_point"],row["status"]=="candidate",self.radius,self.colors[row["type"]])
                self.line_rows.append(dict(source_index=i,type=row["type"],status=row["status"],start=tuple(row["a_point"]),
                                           end=tuple(row["b_point"]),leg=None))
        for aid in sorted(ids):
            geometry.extend(self._atom_geometry[aid])
        self.geometry = geometry
        drawing = self.context_graphics+geometry if self.displayed_indices else []
        cmd.load_cgo(drawing or [cgo.STOP],self.geometry_name,state=self.result["state"],zoom=0)
        cmd.set("static_singletons",0,self.geometry_name,quiet=1)
        cmd.group(self.result["name"],self.geometry_name)
        self._sync_visibility()

    def _sync_visibility(self):
        shown = self._visible and bool(self.displayed_indices)
        existing = set(cmd.get_names("objects"))
        for name in (self.geometry_name,self.measurement_name,self.annotation_name):
            if name in existing:
                (cmd.enable if shown else cmd.disable)(name)

    @_display_update
    def set_context(self,graphics):
        self.context_graphics = list(graphics or [])
        self._redraw_geometry()

    @_display_update
    def set_radius(self,radius):
        self.radius = float(radius)
        if self.measurement_name in cmd.get_names("objects"):
            cmd.set("dash_radius",self.radius*1.3,self.measurement_name,quiet=1)
        self._redraw_geometry()

    @_display_update
    def set_visible(self,visible):
        self._visible = bool(visible)
        self._sync_visibility()

    @_display_update
    def set_kinds(self,visible_kinds):
        wanted = set(visible_kinds)
        if wanted!=self._kinds:
            self._kinds = wanted
            self._rebuild_selection()

    @_display_update
    def set_row_filter(self,allowed_indices):
        wanted = set(allowed_indices)
        if wanted!=self._allowed:
            self._allowed = wanted
            self._rebuild_selection()

    @staticmethod
    def _anchor_visible(projection, point):
        camera = projection.camera_point(point)
        depth = -camera[2]
        if depth < max(.001,projection.view[15]) or depth > projection.view[16]:
            return False
        x,y = projection.project(point)
        return 0 <= x <= projection.width and 0 <= y <= projection.height

    @staticmethod
    def _attached_candidates(spec, projection, width, height, scale, multiple_distances):
        px,py = projection.project(spec["anchor"])
        if spec["role"] == "distance":
            first,second = (projection.project(point) for point in spec["segment"])
            dx,dy = second[0]-first[0],second[1]-first[1]
            length = sqrt(dx*dx+dy*dy)
            normal = (-dy/length,dx/length) if length > 1. else (0.,-1.)
            support = abs(normal[0])*width/2+abs(normal[1])*height/2
            fractions = (.5,.35,.65) if length > 1. else (.5,)
            # A single number sits directly over its dashed segment. Closely
            # spaced pair measurements can use opposite sides of the same
            # segment; their box edge remains within four logical pixels.
            for fraction in fractions:
                point = (first[0]+fraction*dx,first[1]+fraction*dy)
                offsets = [] if multiple_distances else [(0.,0.,0.)]
                for gap in (0.,2.*scale,4.*scale):
                    for sign in (-1.,1.):
                        offsets.append((sign*normal[0]*(support+gap),
                                        sign*normal[1]*(support+gap),gap))
                if multiple_distances:
                    offsets.append((0.,0.,0.))
                for ox,oy,gap in offsets:
                    cx,cy = point[0]+ox,point[1]+oy
                    yield (cx-width/2,cy-height/2,width,height),dict(
                        attachment="segment",line_fraction=fraction,segment_screen=(first,second),
                        attachment_point=point,offset=(ox,oy),midpoint_offset=(cx-px,cy-py),edge_gap_px=gap,
                        max_edge_gap_px=4.*scale,max_offset_px=support+4.*scale)
        else:
            limit = 4.*scale
            offsets = ((0.,0.),(0.,-limit),(0.,limit),(-limit,0.),(limit,0.),
                       (-limit*.7,-limit*.7),(limit*.7,-limit*.7),
                       (-limit*.7,limit*.7),(limit*.7,limit*.7))
            for ox,oy in offsets:
                yield (px+ox-width/2,py+oy-height/2,width,height),dict(
                    attachment="atom" if spec["role"] in ("atom","water") else "residue",
                    attachment_point=(px,py),offset=(ox,oy),max_offset_px=limit)

    @_display_update
    def refresh(self,force=False):
        if self._closed:
            return False
        camera = _camera()
        if not force and camera == self._layout_camera:
            return False
        # Attached captions follow the first changed view sample. Waiting for
        # a second matching sample makes atom text visibly detach in rotation.
        self._layout_camera,self._pending_camera = camera,None
        projection = _Projection(camera)
        graphics,placed,debug = [],[],[]
        self.suppressed_labels = []
        self.hidden_atom_label_count,self.leader_count = 0,0
        self.font_px = projection.font_px
        if self._specs:
            points = self._points or [spec["anchor"] for spec in self._specs]
            center = tuple(sum(axis)/len(points) for axis in zip(*points))
            radius = max(4.,max(sqrt(sum((x-y)**2 for x,y in zip(point,center))) for point in points)+3.)
            self.annotation_world_center = center
            cx,cy,cz = projection.camera_point(center)
            low,high = cmd.get_extent(self.geometry_name,state=self.result["state"])
            corners = [(x,y,z) for x in (low[0],high[0]) for y in (low[1],high[1]) for z in (low[2],high[2])]
            front = max(projection.camera_point(point)[2] for point in corners)+.65
            # Only move the fixed geometry plane backward if the user clips
            # through it; never attach text to a camera-relative near plane.
            projection.front_z = min(front,-max(.1,projection.view[15])-.2)
            forward = projection.front_z-cz
            self.annotation_world_radius = sqrt(2*radius*radius+forward*forward)+2.
            left,bottom = projection.project_camera((cx-radius,cy-radius,projection.front_z))
            right,top = projection.project_camera((cx+radius,cy+radius,projection.front_z))
            scale = projection.font_px/12.
            left,right = max(2.*scale,left),min(projection.width-2.*scale,right)
            top,bottom = max(2.*scale,top),min(projection.height-2.*scale,bottom)
            primary_kind = self.row["type"]
            def priority(spec):
                primary = self.index in spec["source_indices"]
                if spec["role"] == "distance":
                    return (0 if primary else 1 if spec.get("interaction_type") != primary_kind else 2,)
                return ({"atom":3,"water":4,"residue":5}[spec["role"]],not primary)
            specs = sorted(self._specs,key=priority)
            multiple = sum(spec["role"]=="distance" for spec in specs)>1
            for spec in specs:
                if not self._anchor_visible(projection,spec["anchor"]):
                    self.suppressed_labels.append(dict(spec,reason="offscreen_or_clipped"))
                    continue
                cap = projection.font_px*({"distance":.90,"atom":.72,"water":.72,"residue":.78}[spec["role"]])
                width,height = measure(spec["text"],cap)
                best,best_metadata = None,None
                for box,metadata in self._attached_candidates(spec,projection,width,height,scale,multiple):
                    x,y,w,h = box
                    if x < left or y < top or x+w > right or y+h > bottom:
                        continue
                    if any(_overlap(box,old)>0 for old in placed):
                        continue
                    best,best_metadata = box,metadata
                    break
                if best is None:
                    # Keep optional labels local or hide them. Never create a
                    # distant callout or shrink every caption to fit a crowd.
                    self.suppressed_labels.append(dict(spec,reason="collision_or_local_bounds"))
                    continue
                placed.append(best)
                x,y,w,h = best
                append_text(graphics,spec["text"],projection,x,y,cap,spec["color"])
                debug.append(dict(spec,box=best,anchor=projection.project(spec["anchor"]),
                                  leader=None,backend=text_backend(),cap_px=cap,**best_metadata))
        self.hidden_atom_label_count = sum(spec["role"]=="atom" for spec in self.suppressed_labels)
        self.label_layout = debug
        self.annotation_graphics = tuple(graphics)
        cmd.load_cgo(graphics or [cgo.STOP],self.annotation_name,state=self.result["state"],zoom=0)
        cmd.set("static_singletons",0,self.annotation_name,quiet=1)
        cmd.set("cgo_lighting",0,self.annotation_name,quiet=1)
        cmd.group(self.result["name"],self.annotation_name)
        self._sync_visibility()
        return True

    @_display_update
    def close(self):
        self._closed = True
        existing = set(cmd.get_names("objects"))
        failure = None
        for name,expected in ((self.geometry_name,"object:cgo"),(self.measurement_name,"object:measurement"),
                              (self.annotation_name,"object:cgo")):
            try:
                if name in existing and cmd.get_type(name)==expected:
                    cmd.delete(name)
            except Exception as error:
                failure = failure or error
        if failure is not None:
            raise failure
