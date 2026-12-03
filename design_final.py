from lib.Beam import Beam
from lib.Matboard import Matboard, u
import lib.Run as Run
import lib.Vis as Vis

t = Matboard.t.m_as(u.mm)
length, deck, half_box, half_deck = 1260, 120, 40.0, 50.0
web, inner = half_box - t / 2, half_box - t
linkage = 30.0
tab = 5.0

longitudinal_boards = [
    #top flange
    Matboard([(0, deck + 0.5 * t, -half_deck), (length, deck + 0.5 * t, -half_deck), (length, deck + 0.5 * t, half_deck), (0, deck + 0.5 * t, half_deck)], "y"),
    #middle flange between webs
    Matboard([(0, deck - 0.5 * t, -inner), (length, deck - 0.5 * t, -inner), (length, deck - 0.5 * t, inner), (0, deck - 0.5 * t, inner)], "y"),
    #strenthening flange from 185 to 1075 between webs
    Matboard([(185, deck - 1.5 * t, -inner), (1075, deck - 1.5 * t, -inner), (1075, deck - 1.5 * t, inner), (185, deck - 1.5 * t, inner)], "y"),
    #strenthening flange from 320 to 940 between webs
    Matboard([(320, deck - 2.5 * t, -inner), (940, deck - 2.5 * t, -inner), (940, deck - 2.5 * t, inner), (320, deck - 2.5 * t, inner)], "y"),
    #strenthening flange from 440 to 820 between webs
    Matboard([(440, deck - 3.5 * t, -inner), (820, deck - 3.5 * t, -inner), (820, deck - 3.5 * t, inner), (440, deck - 3.5 * t, inner)], "y"),
]

#tabs
longitudinal_boards += [
    Matboard([(0, deck - 0.5 * t, z1), (length, deck - 0.5 * t, z1), (length, deck - 0.5 * t, z2), (0, deck - 0.5 * t, z2)], "y")
    for z1, z2 in [(-half_box - tab, -half_box), (half_box, half_box + tab)]
]

#webs
longitudinal_boards += [
    Matboard([(0, deck, z), (length, deck, z), (length, 0, z), (0, 0, z)], "z")
    for z in (-web, web)
]

#linkages
longitudinal_boards += [
    Matboard([(1016 - linkage / 2, deck, z),(1016 + linkage /2, deck, z), (1016 + linkage /2, 0, z), (1016 - linkage / 2, 0, z)], "z")
    for z in (web - t, web + t)   
]

#linkages
longitudinal_boards += [
    Matboard([(244 - linkage / 2, deck, z),(244 + linkage /2, deck, z), (244 + linkage /2, 0, z), (244 - linkage / 2, 0, z)], "z")
    for z in (-web + t, -web -t)   
]

#reparing matboard between web and diaphragm at 340
longitudinal_boards += [
    Matboard([(340 - 25/2, deck, -web + t),(340 + 25/2, deck, -web + t), (340 + 25/2, 0 , -web + t),(340 - 25/2, 0 , -web + t)],"z")
]

def top_clear_y(x):
    if 440 <= x <= 820:
        return deck - 4 * t
    if 320 <= x <= 940:
        return deck - 3 * t
    if 185 <= x <= 1075:
        return deck - 2 * t
    return deck - t

diaphragm_x = [
    30, 125, 225, 340, 480, 630,
    780, 920, 1035, 1135, 1230
]
diaphragms = [
    Matboard([(x, 0, -inner), (x, top_clear_y(x), -inner), (x, top_clear_y(x), inner), (x, 0, inner)], "x")
    for x in diaphragm_x
]

buckling_dimensions = {
    "middle_flange_width": 2 * inner * u.mm,
    "middle_flange_thickness": 2 * t * u.mm,
    "side_flange_width": (half_deck - half_box) * u.mm,
    "side_flange_thickness": 1 * t * u.mm,
    "web_top": deck * u.mm,
    "web_height": (deck - t) * u.mm,
    "diaphragm_positions": [x * u.mm for x in diaphragm_x],
}

glue = [(deck * u.mm, 2 * tab * u.mm)]

beam_0 = Beam(longitudinal_boards, glue, buckling_dimensions)
beam_1 = Beam(longitudinal_boards + diaphragms, glue, buckling_dimensions)

Vis.sec(beam_0,xs=[0,185,320,440])
Vis.vis(beam_1)
Run.run(beam_0)