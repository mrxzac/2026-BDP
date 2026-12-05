from lib.Beam import Beam
from lib.Matboard import Matboard, u
import lib.Run as Run
import lib.Vis as Vis

t = Matboard.t.m_as(u.mm)
length, deck, half_box, half_deck = 1250, 75, 40.0, 50.0
web, inner = half_box - t / 2, half_box - t
tab = 5.0

longitudinal_boards = [
    # top flange
    Matboard([(0, deck + 0.5 * t, -half_deck), (length, deck + 0.5 * t, -half_deck), (length, deck + 0.5 * t, half_deck), (0, deck + 0.5 * t, half_deck)], "y"),
    # bottom flange
    Matboard([(0, 0.5 * t, -half_box), (length, 0.5 * t, -half_box), (length, 0.5 * t, half_box), (0, 0.5 * t, half_box)], "y"),
]

# tabs
longitudinal_boards += [
    Matboard([(0, deck - 0.5 * t, z1), (length, deck - 0.5 * t, z1), (length, deck - 0.5 * t, z2), (0, deck - 0.5 * t, z2)], "y")
    for z1, z2 in [(-inner, -inner + tab), (inner - tab, inner)]
]

# webs
longitudinal_boards += [
    Matboard([(0, deck, z), (length, deck, z), (length, t, z), (0, t, z)], "z")
    for z in (-web, web)
]

span = 1200
support_L = (length - span) / 2
support_R = support_L + span
offset = 15

diaphragm_x = [
    support_L - offset,
    support_L + offset,
    support_L + span / 3,
    support_L + span * 2 / 3,
    support_R - offset,
    support_R + offset,
]

diaphragms = [
    Matboard([
        (x, t, -inner),
        (x, t, inner),
        (x, deck - t, inner),
        (x, deck - t, inner - tab),
        (x, deck, inner - tab),
        (x, deck, -inner + tab),
        (x, deck - t, -inner + tab),
        (x, deck - t, -inner),
    ], "x")
    for x in diaphragm_x
]

buckling_dimensions = {
    "middle_flange_width": 2 * inner * u.mm,
    "middle_flange_thickness": 1 * t * u.mm,
    "side_flange_width": (half_deck - half_box) * u.mm,
    "side_flange_thickness": 1 * t * u.mm,
    "web_top": deck * u.mm,
    "web_height": (deck) * u.mm,
    "diaphragm_positions": [x * u.mm for x in diaphragm_x],
}

glue = [(deck * u.mm, 2 * (tab + t) * u.mm)]

beam_0 = Beam(longitudinal_boards, glue, buckling_dimensions)
beam_1 = Beam(longitudinal_boards + diaphragms, glue, buckling_dimensions)

# Vis.sec(beam_0)
# Vis.vis(beam_1)
Run.run(beam_0,show=True,load=1)