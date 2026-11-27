"""Draw assigned bond orders without modifying or inferring source chemistry."""

from math import sqrt

from pymol import cgo


def _unit(vector):
    length = sqrt(sum(value*value for value in vector))
    return tuple(value/length for value in vector) if length > 1e-8 else None


def _cross(first, second):
    return (first[1]*second[2]-first[2]*second[1],
            first[2]*second[0]-first[0]*second[2],
            first[0]*second[1]-first[1]*second[0])


def _offset_direction(start, end, neighbors):
    axis = _unit(tuple(b-a for a, b in zip(start, end)))
    if axis is None:
        return (0., 0., 0.)
    # A bonded neighbor defines the local chemical plane. Fixed coordinate
    # axes are only a fallback for an isolated linear fragment.
    for anchor, point in neighbors:
        vector = tuple(p-a for p, a in zip(point, anchor))
        projection = sum(a*b for a, b in zip(vector, axis))
        perpendicular = _unit(tuple(a-projection*b for a, b in zip(vector, axis)))
        if perpendicular is not None:
            return perpendicular
    reference = min(((1.,0.,0.),(0.,1.,0.),(0.,0.,1.)),
                    key=lambda value: abs(sum(a*b for a,b in zip(value,axis))))
    return _unit(_cross(axis, reference)) or (0.,1.,0.)


def draw_bond(start, end, order, radius, left_color, right_color, neighbors=()):
    """Return CGO and stroke metadata for explicit orders 1, 2, 3 or 4.

    Order 4 uses a solid bond and a dashed parallel stroke (aromatic). Orders
    missing or outside this supported set remain single. The central opaque
    stroke covers native user-owned sticks; extra strokes show assigned order.
    """
    try:
        assigned = int(order)
    except (TypeError, ValueError, OverflowError):
        assigned = 1
    if assigned not in (1, 2, 3, 4) or assigned != order:
        assigned = 1
    direction = _offset_direction(start, end, neighbors)
    gap = radius+.16
    offsets = (0., gap) if assigned in (2,4) else ((-gap,0.,gap) if assigned == 3 else (0.,))
    graphics, strokes = [], []
    for offset in offsets:
        first = tuple(a+offset*d for a,d in zip(start,direction))
        second = tuple(b+offset*d for b,d in zip(end,direction))
        width = radius if offset == 0 else min(.075, radius*.65)
        dashed = assigned == 4 and offset != 0
        # Secondary bonds stop short of atom spheres, as in chemical drawings.
        intervals = ((.18,.34),(.42,.58),(.66,.82)) if dashed else ((.13,.87),) if offset else ((0.,1.),)
        for lo, hi in intervals:
            a = tuple(x+(y-x)*lo for x,y in zip(first,second))
            b = tuple(x+(y-x)*hi for x,y in zip(first,second))
            middle = tuple((x+y)/2 for x,y in zip(a,b))
            graphics.extend([cgo.CYLINDER,*a,*middle,width,*left_color,*left_color,
                             cgo.CYLINDER,*middle,*b,width,*right_color,*right_color])
        strokes.append(dict(offset=offset, dashed=dashed, radius=width))
    return graphics, dict(order=assigned, strokes=strokes, start=tuple(start), end=tuple(end))
