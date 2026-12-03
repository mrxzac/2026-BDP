from lib.Beam import Beam
from lib.Matboard import Matboard, u
import lib.Run as Run
import lib.Vis as Vis

t = Matboard.t.m_as(u.mm)
length, deck, half_box, half_deck = 1260, 120, 40.0, 50.0
web, inner = half_box - t / 2, half_box - t
tab = 5.0

longitudinal_boards = [
    # Top flange layer 1 (full length, 100 mm wide: y from deck + t to deck + 2t)
    Matboard([(0, deck + 1.5 * t, -half_deck), (length, deck + 1.5 * t, -half_deck), (length, deck + 1.5 * t, half_deck), (0, deck + 1.5 * t, half_deck)], "y"),
    # Top flange layer 2 (trimmed to center 230..1030 mm, 100 mm wide: y from deck to deck + t)
    Matboard([(230, deck + 0.5 * t, -half_deck), (1030, deck + 0.5 * t, -half_deck), (1030, deck + 0.5 * t, half_deck), (230, deck + 0.5 * t, half_deck)], "y"),
    # Top flange layer 4 (added at midspan 330..930 mm, 100 mm wide: y from deck + 2t to deck + 3t)
    Matboard([(330, deck + 2.5 * t, -half_deck), (930, deck + 2.5 * t, -half_deck), (930, deck + 2.5 * t, half_deck), (330, deck + 2.5 * t, half_deck)], "y"),
    # Top flange layer 3 - middle flange (trimmed to 230..1030 mm: y from deck - t to deck)
    Matboard([(230, deck - 0.5 * t, -inner), (1030, deck - 0.5 * t, -inner), (1030, deck - 0.5 * t, inner), (230, deck - 0.5 * t, inner)], "y"),
]

# Top flange layer 3 - 5 mm outer tabs (full length, y from deck - t to deck)
longitudinal_boards += [
    Matboard([(0, deck - 0.5 * t, z1), (length, deck - 0.5 * t, z1), (length, deck - 0.5 * t, z2), (0, deck - 0.5 * t, z2)], "y")
    for z1, z2 in [(-half_box - tab, -half_box), (half_box, half_box + tab)]
]

# Two vertical webs (80 mm outer-to-outer width, y from 0 to deck)
longitudinal_boards += [
    Matboard([(0, deck, z), (length, deck, z), (length, 0, z), (0, 0, z)], "z")
    for z in (-web, web)
]

# 13 internal diaphragms (evenly spaced every 100 mm from x = 30 to 1230)
diaphragm_x = [30, 130, 230, 330, 430, 530, 630, 730, 830, 930, 1030, 1130, 1230]
diaphragms = [
    Matboard([(x, 0, -inner), (x, deck - t, -inner), (x, deck - t, inner), (x, 0, inner)], "x")
    for x in diaphragm_x
]

buckling_dimensions = {
    "middle_flange_width": 2 * inner * u.mm,
    "middle_flange_thickness": 4 * t * u.mm,
    "side_flange_width": (half_deck - half_box) * u.mm,
    "side_flange_thickness": 3 * t * u.mm,
    "web_top": deck * u.mm,
    "web_height": (deck - t) * u.mm,
    "diaphragm_positions": [x * u.mm for x in diaphragm_x],
}
glue = [(deck * u.mm, 2 * tab * u.mm)]

beam_0 = Beam(longitudinal_boards, glue, buckling_dimensions)
beam_1 = Beam(longitudinal_boards + diaphragms, glue, buckling_dimensions)

Vis.sec(beam_0,xs=[0,230,330])
Run.run(beam_0)
Vis.vis(beam_1)