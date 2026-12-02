import vector
import sys
import numpy as np
import sympy as sp
import ast
import matplotlib.pyplot as plt
import EMdriftsLERP as EM

TICK_SPEED = .001E-9 # moving forward at n nanosecond increments
NUM_DATA = 50


# ---------------------      my program VVV         --------------------------- #

# print("Arguments:", sys.argv[0:])


print("enter E field, B field, and particle details\n")

Efield = input("E field format: [E_x,E_y,E_z], OR 0\n")
Bfield = input("B field format: [B_x,B_y,B_z], OR 0\n") 
Pdeets = input("Particle details: [q, m] OR 0 (defaults to electron)\n")
Vdeets = input("Particle Velocity: [v_x, v_y, v_z] OR 0 \n")

# if len(sys.argv) > 1:
#     with open(str(sys.argv[1]), "r", encoding="utf-8") as file:
#         Efield = file.readline()
#         Bfield = file.readline()
#         Pdeets = file.readline()
#         Vdeets = file.readline()

if Efield == "0":
    Efield = "[0,0,0]"
Eexpr = sp.parse_expr(Efield)
# Ebar = np.array(ast.literal_eval(Efield))
expr_list = sp.sympify(Eexpr, locals={'x': EM.x, 'y': EM.y, 'z': EM.z, 't' : EM.t})
Ebar = sp.lambdify((EM.x, EM.y, EM.z, EM.t), expr_list, 'numpy')
if Bfield == "0":
    Bfield = "[0,0,0]"
Bexpr = sp.parse_expr(Bfield)
# Bbar = np.array(ast.literal_eval(Bfield))
expr_list = sp.sympify(Bexpr, locals={'x': EM.x, 'y': EM.y, 'z': EM.z, 't' : EM.t})
Bbar = sp.lambdify((EM.x, EM.y, EM.z, EM.t), expr_list, 'numpy')


Pbar = np.array(ast.literal_eval(Pdeets))
if Pdeets == "0":
    Pbar = [EM.E_CHARGE, EM.E_MASS]
if Vdeets == "0":
    Vdeets = "[0,0,0]"
# try :
#     Pbar = np.array(ast.literal_eval(Pdeets))
# except SyntaxError:
#     Pbar = "[1.6e-19, 9.11e-27, 0, 0, 0]"
#     print("particle as:" + Pbar)
my_E = EM.EM_field(Ebar, Bbar)
my_Part = EM.Particle(Pbar[0], Pbar[1], np.array(ast.literal_eval(Vdeets)))
# ---------------------      PARSING ARGUMENTS ^^^ --------------------------- #

verbose = False
tickspd = TICK_SPEED
time = 0.00
while (time < tickspd*NUM_DATA):
    my_E.lorentz_force(my_Part)
    my_Part.process(tickspd)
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
            x, y, z = np.array(my_Part.pos).T
            fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
            ax.scatter(x, y, z)
            # ax.set(xticklabels=[],
            #     yticklabels=[],
            #     zticklabels=[]) # empty axes
            ax.set_xlabel('X')
            ax.set_ylabel('Y')
            ax.text(x[0],y[0],z[0], "start", fontsize=10,color='black')
            # ax.annotate("start: " + str(my_Part.pos[0]), (0, 0), textcoords="offset points", xytext=(0, 8), ha="center")               
            # plt.annotate("start", (x[0], y[0]))
            # ax.annotate("end", (x[-1], y[-1]))
            plt.show()
        case "next":
            oldtime = time
            while (time < (oldtime + tickspd*NUM_DATA)):
                my_E.lorentz_force(my_Part)
                my_Part.process(tickspd, verbose)
                time += tickspd
            print(str(NUM_DATA) + " ticks advanced (" + str(tickspd*1e9) + "  nanoseconds each). time = " + str(time))
        case "v":
            verbose = True
        case "tick":
            newtick = input("Change tick speed (in nanoseconds, default = .01) ")
            
            tickspd = float(newtick) * 1e-9

        case _:
            print(req + "<-- you just typed that...")
            print("bad cmd. q to exit")
        
