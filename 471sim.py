import vector
import sys
import numpy as np
import sympy as sp
import ast
import matplotlib.pyplot as plt
import EMdrifts 

TICK_SPEED = .1E-9 # moving forward at 5 nanosecond increments
NUM_DATA = 10


x = sp.symbols('x')
y = sp.symbols('y')
z = sp.symbols('z')
t = sp.symbols('t')

Ef = np.array([x, 0, 0])
Bf = np.array([0, 1, 0])
pq = -1.6e-19
pmass = 9.11e-31
pvel = np.array([0,0,0], dtype=float)

# ---------------------      my program VVV         --------------------------- #
my_E = EMdrifts.EM_field(Ef, Bf)
my_Part = EMdrifts.Particle(pq, pmass, pvel)
# ---------------------      PARSING ARGUMENTS ^^^ --------------------------- #


verbose = False
tickspd = TICK_SPEED
newtick = input("Change tick speed (in nanoseconds, default = .1) ")
if newtick == "":
    newtick = .1
tickspd = float(newtick) * 1e-9
time = 0.00
num_data = NUM_DATA

while (time < tickspd*num_data):
    my_Part.process(tickspd, my_E, verbose)
    time += tickspd



while (True):
    req = input("Do what? (q to exit) % ")
    match req:
        case "q":
            sys.exit()
        case "g":
            print(my_E.Efield)
        case "sin":
            x = np.linspace(0, 10, 10)
            y = np.sin(x)
            fig, ax = plt.subplots()
            ax.plot(x, y)
            plt.show()
        case "plot":
            x, y, z = np.array(my_Part.positions).T
            fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
            ax.scatter(x, y, z)
            # ax.set(xticklabels=[],
            #     yticklabels=[],
            #     zticklabels=[]) # empty axes
            ax.set_xlabel('X')
            ax.set_ylabel('Y')
            ax.text(x[0],y[0],z[0], "start", fontsize=10,color='black')
            # ax.annotate("start: " + str(my_Part.positions[0]), (0, 0), textcoords="offset points", xytext=(0, 8), ha="center")               
            # plt.annotate("start", (x[0], y[0]))
            # ax.annotate("end", (x[-1], y[-1]))
            plt.show()
        case "next":
            oldtime = time
            while (time < (oldtime + tickspd*NUM_DATA)):
                my_Part.process(tickspd, my_E, verbose)
                time += tickspd
            print("10 ticks advanced (" + str(tickspd*1e9) + "  nanoseconds each). time = " + str(time))
        case "v":
            verbose = True
        case "tick":
            newtick = input("Change tick speed (in nanoseconds, default = 5) ")
            if newtick == "":
                newtick = 5
            tickspd = float(newtick) * 1e-9
        # case "show B":
        #     np.meshgrid()
        #     plt.quiver(my_E.Bfield)
        # case "show E":
        #     plt.quiver(my_E.Efield)
        case _:
            print(req + "<-- you just typed that...")
            print("bad cmd. q to exit")
        
