import vector
import numpy as np
import sympy as sp
from sympy.abc import x, y, z, t
import ast

E_CHARGE = -1.6e-19
P_MASS = 1.67e-27
E_MASS = 9.11e-31
C = 2.998e8

class Particle:

    def __init__(self, q, m, vel):
        self.charge = q
        self.mass = m
        self.velocity = vel
        self.positions = [np.array([0,0,0], dtype=float)]
        self.prev_vel = np.array([0,0,0], dtype=float)
        self.accel = np.array([0,0,0], dtype=float)
        self.time = 0

    def apply_force(self, force: np.array):
        self.accel = self.accel + (force / self.mass)

    def process_LERP(self,delta,verbose = False):
        self.time += delta
        if (np.linalg.norm(self.velocity + self.accel*(delta)) > .1*C): #relativistic velocity
            self.velocity = (self.velocity + self.accel*(delta))/(1 + 
            (np.linalg.norm(self.velocity)*np.linalg.norm(self.accel)*(delta))/(C*C))
        else:   
            self.velocity = self.velocity + self.accel*(delta)
        newpos = self.positions[-1] + self.velocity*delta
        self.positions.append(newpos)
        if verbose:
            print("loc: ["+ f"{newpos[0]:.2E}" + " ", end="")
            print(f"{newpos[1]:.2E}" + " ", end="")
            print(f"{newpos[2]:.2E}" + "] ", end="")
            print(" at ", end="")
        print("time: " + f"{self.time:.4E}")
        self.accel = np.array([0,0,0])
        pass

    def process(self,delta, EM: EM_field, verbose = False):
        l_force = EM.lorentz_force(self)
        velint = sp.integrate(l_force/self.mass, (t, self.time, self.time+delta))
        if (np.linalg.norm(self.velocity + velint) > .1*C): #relativistic velocity
            self.velocity = (self.velocity + velint)/(1 + 
            (np.linalg.norm(self.velocity)*np.linalg.norm(velint))/(C*C))
        else:   
            self.velocity = self.velocity + velint
        
        newpos = self.positions[-1] + sp.integrate(self.velocity, (t, self.time, self.time+delta))
        self.positions.append(newpos)
        if verbose:
            print("loc: ["+ f"{newpos[0]:.2E}" + " ", end="")
            print(f"{newpos[1]:.2E}" + " ", end="")
            print(f"{newpos[2]:.2E}" + "] ", end="")
            print(" at ", end="")
        print("time: " + f"{self.time:.4E}")
        self.accel = np.array([0,0,0])
        self.time += delta
        pass




class EM_field:
    # E_x = 0, E_y = 0, E_z = 0
    # B_x = 0, B_y = 0, B_z = 0
    # Efield = np.array([0,0,0], dtype=float)
    # Bfield = np.array([0,0,0], dtype=float)
    def __init__(self, Ef: np.array, Bf: np.array):
        self.Efield = Ef
        self.Bfield = Bf

    
    def field_experience(self, part: Particle):
        self.lorentz_force(part)

    
    def drift_ExB(self, part: Particle):
        force = np.cross(self.Efield, self.Bfield)
        part.apply_force(force)

    
    def drift_gradB(self, part: Particle):
        vperp = part.velocity
        Bmag = np.linalg.norm(self.Bfield)
        gradB = sp.derive_by_array(self.Bfield, x) # i dont know about this one...
        gradB = gradB.evalf(part.positions[-1][0], part.positions[-1][1], part.positions[-1][2])
        larmor = (vperp*part.mass)/(part.charge*Bmag)
        vel = .5 * vperp * larmor * np.cross(self.Bfield,gradB)/(Bmag*Bmag)
        part.velocity += vel

    
    def drift_polarization(self, part: Particle):
        Edot = self.Efield
        pass

    
    def lorentz_force(self, part: Particle):
        force = part.charge*(self.Efield + (np.cross(part.velocity, self.Bfield)))
        # part.apply_force(force)
        return force

