from lib.Beam import Beam
from lib.Matboard import Matboard, u
import lib.Run as Run
import lib.Vis as Vis

t = Matboard.t.m_as(u.mm)  # 1.27 mm
length, deck, half_box, half_deck = 1260, 120, 40.0, 50.0
web, inner = half_box - t / 2, half_box - t
tab_top = 5.0

longitudinal_boards = [
    # Top deck flange (100 mm wide, y from deck - t to deck)
    Matboard([(0, deck - t / 2, -half_deck), (length, deck - t / 2, -half_deck),
              (length, deck - t / 2, half_deck), (0, deck - t / 2, half_deck)], "y"),
    
    # Top glue tabs (5 mm wide on each side, y from deck - 2t to deck - t)
    Matboard([(0, deck - 1.5 * t, -half_box - tab_top), (length, deck - 1.5 * t, -half_box - tab_top),
              (length, deck - 1.5 * t, -half_box), (0, deck - 1.5 * t, -half_box)], "y"),
    Matboard([(0, deck - 1.5 * t, half_box), (length, deck - 1.5 * t, half_box),
              (length, deck - 1.5 * t, half_box + tab_top), (0, deck - 1.5 * t, half_box + tab_top)], "y"),
    
    # Left and right webs (outer width 80 mm, y from 0 to deck - t)
    Matboard([(0, 0, -web), (length, 0, -web),
              (length, deck - t, -web), (0, deck - t, -web)], "z"),
    Matboard([(0, 0, web), (length, 0, web),
              (length, deck - t, web), (0, deck - t, web)], "z"),
    
    # Bottom flange (between inner web faces, y from 0 to t)
    Matboard([(0, t / 2, -inner), (length, t / 2, -inner),
              (length, t / 2, inner), (0, t / 2, inner)], "y"),
]

# 13 equally spaced diaphragms (matching spacing in reference config)
diaphragm_x = [30, 130, 230, 330, 430, 530, 630, 730, 830, 930, 1030, 1130, 1230]
diaphragms = [
    Matboard([(x, t, -inner), (x, deck - t, -inner),
              (x, deck - t, inner), (x, t, inner)], "x")
    for x in diaphragm_x
]

buckling_dimensions = {
    "middle_flange_width": 2 * inner * u.mm,
    "middle_flange_thickness": 1 * t * u.mm,
    "side_flange_width": (half_deck - half_box) * u.mm,
    "side_flange_thickness": 1 * t * u.mm,
    "web_top": (deck - t) * u.mm,
    "web_height": (deck - 2 * t) * u.mm,
    "diaphragm_positions": [x * u.mm for x in diaphragm_x],
}

# Glue shear plane at y = deck - t (width = 2 * web thickness + 2 * top tab width)
glue = [((deck - t) * u.mm, (2 * t + 2 * tab_top) * u.mm)]

beam_0 = Beam(longitudinal_boards, glue, buckling_dimensions)
beam_1 = Beam(longitudinal_boards + diaphragms, glue, buckling_dimensions)

Vis.sec(beam_0)
Run.run(beam_0)
Vis.vis(beam_1)