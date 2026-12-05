import numpy as np

import lib.compute as compute

u = compute.u
d = compute.d

"""
This class is the basic component of the script, beam functions, simulations
are built on this class.
"""
class Matboard:
    s_t = 30 * u.MPa 
    """ tensile stress """
    s_c = 6 * u.MPa     
    """ compressive stress """
    s_s = 4 * u.MPa     
    """ shear stress """
    E_m = 4000 * u.MPa  
    """ Young's Modulus """
    v_m = 0.2           
    """ Poisson's Ratio """
    t = 1.27 * u.mm   
    """ thickness """
    s_g = 2 * u.MPa 
    """ glue shear strength"""

    def __init__(self, vertices, dirc):
        """
        Initialize a Matboard object by specifying the coordinates
        of each vertex of its central cross-section and its normal
        direction
        """
        self.dirc = dirc
        self.vertices = compute.points_in_mm(vertices)

    def _section(self, dirc, val):
        """
        This function returns the cross sections about the 'dirc' axis at value
        of 'val'.
        returns the coordinates of the vertices.
        
        The algorithm is finding the two vertices in a row thats crossing the 
        value 'val' in the 'dirc' axis, and their coordination extends by the 
        matboard thickness to form a rectangle.(when direction is perpendicular
        to the matboard direction)
        """
        axis = d[dirc]
        normal_axis = d[self.dirc]
        vertices = u.Quantity(self.vertices, u.mm)
        position = u.Quantity(val, u.mm)
        half_thickness = self.t / 2

        if dirc == self.dirc:
            board_pos = vertices[0, axis]
            if board_pos - half_thickness <= position <= board_pos + half_thickness:
                section = vertices.copy()
                section[:, axis] = position
                return section
            return np.empty((0, 3)) * u.mm

        descending = ascending = None
        for start, end in zip(vertices, np.roll(vertices, -1, axis=0)):
            low, high = sorted((start[axis], end[axis]))
            if low == high or not low <= position <= high:
                continue

            fraction = (position - start[axis]) / (end[axis] - start[axis])
            point = (1 - fraction) * start + fraction * end
            point[axis] = position
            if start[axis] > end[axis]:
                descending = point
            else:
                ascending = point

        if descending is None or ascending is None or (descending == ascending).all():
            return np.empty((0, 3)) * u.mm

        offset = np.zeros(3) * u.mm
        offset[normal_axis] = half_thickness
        return np.stack([
            descending - offset, descending + offset,
            ascending + offset, ascending - offset,
        ])

    def get_sec_below_mm(self, x, y, dirc='y'):
        """
        Used to find the section thats below a certian level to calculate
        the first moment of area, same algorithm as above and polygon clipping.
        """
        points = self.get_sec_mm("x", x)
        axis = d[dirc]
        level = u.Quantity(y,u.mm).magnitude
        if len(points) < 3:
            return np.empty((0, 3))
        if level <= points[:, axis].min():
            return np.empty((0, 3))
        if level >= points[:, axis].max():
            return points
        result = []
        for start, end in zip(points, np.roll(points, -1, axis=0)):
            inside_start = start[axis] <= level
            inside_end = end[axis] <= level
            if inside_start:
                result.append(start)
            if inside_start != inside_end:
                fraction = (level - start[axis]) / (
                    end[axis] - start[axis]
                )
                intersection = start + fraction * (end - start)
                intersection[axis] = level
                result.append(intersection)
        return np.asarray(result).reshape(-1, 3)
    
    def get_sec_mm(self, dirc, val):
        """
        get section at value
        """
        return self._section(dirc, val).magnitude

    def get_sec(self, dirc, val):
        points = self._section(dirc, val)
        if dirc == self.dirc:
            return [tuple(point) for point in points]
        return [list(point) for point in points]

    def get_sec_area(self, dirc, val):
        """
        Using the help functions in the compute.py, compute the polygon area 
        of the cross section using shoelace algorithm.
        """
        return compute.polygon_area(self.get_sec_mm(dirc, val))

    def get_sec_center(self, dirc, val):
        return compute.geometric_centroid(self.get_sec_mm(dirc, val))
