import vector
import numpy as np
import sympy as sp
from sympy.abc import x, y, z, t
import ast

E_CHARGE = -1.6e-19
P_MASS = 1.67e-27
E_MASS = 9.11e-31
C = 2.998e8

x, y, z, t = sp.symbols('x y z t')


class Particle:
    # charge = 0
    # mass = E_MASS
    # pos = [np.array([0,0,0], dtype=float)]
    # velocity = np.array([0,0,0], dtype=float)
    # prev_vel = np.array([0,0,0], dtype=float)
    # accel = np.array([0,0,0], dtype=float)
    # time = 0

    def __init__(self, q, m, vel):
        self.charge = q
        self.mass = m
        self.velocity = vel
        self.pos = [np.array([0,0,0], dtype=float)]
        self.prev_vel = np.array([0,0,0], dtype=float)
        self.accel = np.array([0,0,0], dtype=float)
        self.time = 0

    def apply_force(self, force: np.array):
        self.accel = self.accel + (force / self.mass)

    def process(self,delta,verbose = False):
        self.time += delta
        if (np.linalg.norm(self.velocity + self.accel*(delta)) > .1*C): #relativistic velocity
            self.velocity = (self.velocity + self.accel*(delta))/(1 + 
            (np.linalg.norm(self.velocity)*np.linalg.norm(self.accel)*(delta))/(C*C))
        else:   
            self.velocity = self.velocity + self.accel*(delta)
        newpos = self.pos[-1] + self.velocity*delta
        self.pos.append(newpos)
        if verbose:
            print("loc: ["+ f"{newpos[0]:.2E}" + " ", end="")
            print(f"{newpos[1]:.2E}" + " ", end="")
            print(f"{newpos[2]:.2E}" + "] ", end="")
            print(" at ", end="")
        print("time: " + f"{self.time:.4E}" + " ", end="")
        self.accel = np.array([0,0,0])
        pass

    def process_spatial(self,delta, verbose = False):
        self.time += delta
        if (np.linalg.norm(self.velocity + self.accel*(delta)) > .1*C): #relativistic velocity
            self.velocity = (self.velocity + self.accel*(delta))/(1 + 
            (np.linalg.norm(self.velocity)*np.linalg.norm(self.accel)*(delta))/(C*C))
        else:   
            self.velocity = self.velocity + self.accel*(delta)
        newpos = self.pos[-1] + self.velocity*delta
        self.pos.append(newpos)
        if verbose:
            print("loc: ["+ f"{newpos[0]:.2E}" + " ", end="")
            print(f"{newpos[1]:.2E}" + " ", end="")
            print(f"{newpos[2]:.2E}" + "] ", end="")
            print(" at ", end="")
        print("time: " + f"{self.time:.4E}")
        self.accel = np.array([0,0,0])
        pass




class EM_field:
    # E_x = 0, E_y = 0, E_z = 0
    # B_x = 0, B_y = 0, B_z = 0
    # Efield = np.array([0,0,0], dtype=float)
    # Bfield = np.array([0,0,0], dtype=float)
    def __init__(self, Ef: np.array, Bf: np.array):
        self.Efield = Ef
        self.Bfield = Bf

    
    def lorentz_force(self, part: Particle):
        force = part.charge*(self.Efield(part.pos[-1][0], part.pos[-1][1], part.pos[-1][2], part.time) + 
        (np.cross(part.velocity, self.Bfield(part.pos[-1][0], part.pos[-1][1], part.pos[-1][2], part.time))))
        if force is sp.Expr:
            force.subs({x : part.pos[-1][0], y : part.pos[-1][1], z : part.pos[-1][2], t : part.time})
        part.apply_force(force)

