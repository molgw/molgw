##################################################
#
# This file is part of MOLGW
# Author: Fabien Bruneval
#
# Gaussian cube files
#
##################################################


########################################################################
# Load a gaussian cube file into a class
class GaussianCube:
    def __init__(self, filename):
        self.atoms_element = []
        self.atoms_position = []
        self.nx = 0
        self.ny = 0
        self.nz = 0
        self.dx = []
        self.dy = []
        self.dz = []
        self.rr = []
        self.data = []
        self.dv = 0.0

        with open(filename, "r") as cf:
            cf.readline()
            cf.readline()

            line = cf.readline().split()
            natom = int(line[0])
            r0 = [float(x) for x in line[1:5]]
            line = cf.readline().split()
            self.nx = int(line[0])
            self.dx = [float(x) for x in line[1:5]]
            line = cf.readline().split()
            self.ny = int(line[0])
            self.dy = [float(x) for x in line[1:5]]
            line = cf.readline().split()
            self.nz = int(line[0])
            self.dz = [float(x) for x in line[1:5]]
            for i in range(natom):
                line = cf.readline().split()
                self.atoms_element.append(int(line[0]))
                self.atoms_position.append([float(line[2]), float(line[3]), float(line[4])])
            for line in cf:
                self.data.extend(float(x) for x in line.split())

        for ix in range(self.nx):
            for iy in range(self.ny):
                for iz in range(self.nz):
                    x = r0[0] + ix * self.dx[0] + iy * self.dy[0] + iz * self.dz[0]
                    y = r0[1] + ix * self.dx[1] + iy * self.dy[1] + iz * self.dz[1]
                    z = r0[2] + ix * self.dx[2] + iy * self.dy[2] + iz * self.dz[2]
                    self.rr.append([x, y, z])
        # determinant of the voxel vectors
        self.dv = (self.dx[0] * self.dy[1] * self.dz[2]
                   + self.dx[1] * self.dy[2] * self.dz[0]
                   + self.dx[2] * self.dy[0] * self.dz[1]
                   - self.dx[2] * self.dy[1] * self.dz[0]
                   - self.dx[0] * self.dy[2] * self.dz[1]
                   - self.dx[1] * self.dy[0] * self.dz[2])


# Former name
gaussian_cube = GaussianCube
