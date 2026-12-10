import gurobipy as gp
from gurobipy import GRB
import numpy as np

#max 2.71
#mean 1.05

MAX_CPU_TIME = 3600
EPSILON = 1e-6

def lsr_std_math_mip(N, PP, PR, FP, FR, HP, HR, D, R, SD, SR, yp_sol, yr_sol):

	yp_val = np.zeros(N)
	yr_val = np.zeros(N)

	try:

		# create model
		model = gp.Model("lsr_std_math_mip")

		# create variables
		xp = model.addVars(list(range(N)), vtype=GRB.CONTINUOUS, name="xp")
		xr = model.addVars(list(range(N)), vtype=GRB.CONTINUOUS, name="xr")
		sp = model.addVars(list(range(N)), vtype=GRB.CONTINUOUS, name="sp")
		sr = model.addVars(list(range(N)), vtype=GRB.CONTINUOUS, name="sr")
		yp = model.addVars(list(range(N)), lb=0.0, ub=1.0, vtype=GRB.BINARY, name="yp")
		yr = model.addVars(list(range(N)), lb=0.0, ub=1.0, vtype=GRB.BINARY, name="yr")

		# fix variables yp, yr
		for i in range(N):
			yp[i].start = yp_sol[i]
			yr[i].start = yr_sol[i]
		
		model.update()
		
		# set objective
		model.setObjective(gp.quicksum(
			PP[i]*xp[i] + sp[i]*HP[i] + yp[i]*FP[i] + 
			xr[i]*PR[i] + sr[i]*HR[i] + yr[i]*FR[i] for i in range(N)), sense = GRB.MINIMIZE)

		# add constraints
		model.addConstr(xp[0] + xr[0] - sp[0] == D[0])

		model.addConstrs(sp[i-1] + xp[i] + xr[i] - sp[i] == D[i] for i in range(N) if i > 0 )
		
		model.addConstr(R[0] - xr[0] - sr[0] == 0)
		
		model.addConstrs(sr[i-1] + R[i] - xr[i] - sr[i] == 0 for i in range(N) if i > 0)
		
		model.addConstrs(xp[i] - yp[i]*SD[i][N-1] <= 0 for i in range(N))
		
		model.addConstrs(xr[i] - yr[i]*min(SR[0][i], SD[i][N-1]) <= 0 for i in range(N))
	   
	    #model.write("instance.lp")

		# set parameters 
		model.setParam(GRB.Param.TimeLimit, MAX_CPU_TIME)
		model.setParam(GRB.Param.MIPGap, EPSILON)
		model.setParam(GRB.Param.Threads,1)
		#model.setParam(GRB.Param.Cuts, 0)
		#model.setParam(GRB.Param.Presolve,0)

		# relax model
		#for v in model.getVars():
		#	v.setAttr('vtype', 'C')

		# optimize model
		model.optimize()

		tmp = 0
		if model.status == GRB.OPTIMAL:
			tmp = 1

		objval = model.ObjVal
		objbound = model.ObjBound
		mipgap = model.MIPGap
		runtime = model.Runtime
		nodecount = model.NodeCount
	
	except gp.GurobiError as e:
		print('Error code ' + str(e.errno) + ': ' + str(e))

	return objval, objbound, mipgap, runtime, nodecount, tmp

	
def lsr_std_mip(N, PP, PR, FP, FR, HP, HR, D, R, SD, SR):
	try:

		# create model
		model = gp.Model("lsr_std_mip")

		# create variables
		#xp = model.addVars(list(range(N)), vtype=GRB.CONTINUOUS, name="xp")
		#xr = model.addVars(list(range(N)), vtype=GRB.CONTINUOUS, name="xr")
		xp = model.addVars(list(range(N)), vtype=GRB.INTEGER, name="xp") # integer version
		xr = model.addVars(list(range(N)), vtype=GRB.INTEGER, name="xr") # integer version

		#sp = model.addVars(list(range(N)), vtype=GRB.CONTINUOUS, name="sp")		
		#sr = model.addVars(list(range(N)), vtype=GRB.CONTINUOUS, name="sr")
		sp = model.addVars(list(range(N)), vtype=GRB.CONTINUOUS, name="sp")	# integer version
		sr = model.addVars(list(range(N)), vtype=GRB.CONTINUOUS, name="sr") # integer version

		
		yp = model.addVars(list(range(N)), vtype=GRB.BINARY, name="yp")
		yr = model.addVars(list(range(N)), vtype=GRB.BINARY, name="yr")
		
		model.update()

		# set objective
		model.setObjective(gp.quicksum(
			PP[i]*xp[i] + HP[i]*sp[i] + FP[i]*yp[i] +  
			PR[i]*xr[i] + HR[i]*sr[i] + yr[i]*FR[i] for i in range(N)), sense = GRB.MINIMIZE)

		# add constraints
		model.addConstr(xp[0] + xr[0] - sp[0] == D[0])

		model.addConstrs(sp[i-1] + xp[i] + xr[i] - sp[i] == D[i] for i in range(N) if i > 0 )
		
		model.addConstr(R[0] - xr[0] - sr[0] == 0)
		
		model.addConstrs(sr[i-1] + R[i] - xr[i] - sr[i] == 0 for i in range(N) if i > 0)

		model.addConstrs(xp[i] - yp[i]*SD[i][N-1] <= 0 for i in range(N))		
		
		model.addConstrs(xr[i] - yr[i]*min(SR[0][i], SD[i][N-1]) <= 0 for i in range(N))
		
		
		# new inequalities
		
		for t in range(2,N): # constraint 30
			for l in range(t,N):
			    model.addConstrs(sp[t-1] + gp.quicksum(SD[k][l]*(yp[k] + yr[k]) for k in range(t,l)) >= SD[t][l])
 
		for t in range(1,N): # constraint 31
			for l in range(t,N):
			    model.addConstrs(sr[l] + gp.quicksum(SR[t][k]*(yr[k]) for k in range(t,l)) >= SR[t][l])


		for t in range(2,N): # constraint 32
			for l in range(t,N):
			    model.addConstrs(sp[t-1] + gp.quicksum(SD[k][l]*yp[k] for k in range(t,l)) + 
			    gp.quicksum(min(SR[1][k],SD[k][l])*yr[k] for k in range(t,l)) >= SD[t][l])

		# export .lp
		#model.write("instance.lp")

		# parameters 
		model.setParam(GRB.Param.TimeLimit, MAX_CPU_TIME)
		model.setParam(GRB.Param.MIPGap, EPSILON)
		model.setParam(GRB.Param.Threads, 1)
		#model.setParam(GRB.Param.Cuts, 0)
		#model.setParam(GRB.Param.Presolve, 0)
		#model.setParam(GRB.Param.SolutionLimit, 1)

		# optimize model
		model.optimize()
		
		tmp = 0
		if model.status == GRB.OPTIMAL:
			tmp = 1

		#xp_sol = [xp[i].X for i in range(N)]
		#xr_sol = [xr[i].X for i in range(N)]
		#sp_sol = [sp[i].X for i in range(N)]
		#sr_sol = [sr[i].X for i in range(N)]
		#yp_sol = [yp[i].X for i in range(N)]
		#yr_sol = [yr[i].X for i in range(N)]
	
		objval = model.ObjVal
		objbound = model.ObjBound 
		mipgap = model.MIPGap
		runtime = model.Runtime
		nodecount = model.NodeCount 

	except gp.GurobiError as e:
		print('Error code ' + str(e.errno) + ': ' + str(e))
			
	return objval, objbound, mipgap, runtime, nodecount, tmp


def lsr_std_lp(N, PP, PR, FP, FR, HP, HR, D, R, SD, SR):
	try:

		# create model
		model = gp.Model("lsr_std_lp")

		# create variables
		xp = model.addVars(list(range(N)), vtype=GRB.CONTINUOUS, name="xp")
		yp = model.addVars(list(range(N)), vtype=GRB.BINARY, name="yp")
		sp = model.addVars(list(range(N)), vtype=GRB.CONTINUOUS, name="sp")
		xr = model.addVars(list(range(N)), vtype=GRB.CONTINUOUS, name="xr")
		yr = model.addVars(list(range(N)), vtype=GRB.BINARY, name="yr")
		sr = model.addVars(list(range(N)), vtype=GRB.CONTINUOUS, name="sr")
		
		model.update()

		# set objective
		model.setObjective(gp.quicksum(
			PP[i]*xp[i] + HP[i]*sp[i] + FP[i]*yp[i] + 
			PR[i]*xr[i] + HR[i]*sr[i] + FR[i]*yr[i] for i in range(N)) , sense = GRB.MINIMIZE)

		# add constraints
		model.addConstr(xp[0] + xr[0] - sp[0] == D[0])

		model.addConstrs(sp[i-1] + xp[i] + xr[i] - sp[i] == D[i] for i in range(N) if i > 0 )

		model.addConstr(R[0] - xr[0] - sr[0] == 0)

		model.addConstrs(sr[i-1] + R[i] - xr[i] - sr[i] == 0 for i in range(N) if i > 0)

		model.addConstrs(xp[i] - yp[i]*SD[i][N-1] <= 0 for i in range(N))

		model.addConstrs(xr[i] - yr[i]*min(SR[0][i], SD[i][N-1]) <= 0 for i in range(N))

		# relax model
		for v in model.getVars():
			v.setAttr('vtype', 'C')
	    
		# export .lp
		#model.write("instance.lp")

		# parameters 
		model.setParam(GRB.Param.TimeLimit, MAX_CPU_TIME)
		model.setParam(GRB.Param.MIPGap, EPSILON)
		model.setParam(GRB.Param.Threads, 1)
		#model.setParam(GRB.Param.Cuts, 0)
		#model.setParam(GRB.Param.Presolve, 0)

		# optimize model
		model.optimize()
				
		objval = model.ObjVal
		runtime = model.Runtime

	except gp.GurobiError as e:
		print('Error code ' + str(e.errno) + ': ' + str(e))

	return objval, runtime
