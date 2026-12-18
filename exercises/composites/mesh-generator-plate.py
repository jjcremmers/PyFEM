#==================================================================
#  Python script to generate a mesh for a plate with
#  dimensions a x b.
#
#  The nodes on the bottom boundaries are stored in 
#  nodegroup y0, on the top boundary in group y1. 
#  The nodes on the left and right boundary are stored in 
#  nodegroups x0 and x1 respectively
#==================================================================

# Panel dimensions

length = 200.0 
width  = 100.0

# Number of elements in x and y direction

nx = 5
ny = 5

# output filename

filename = "mesh.dat" 

# No modifications below this line

dx = length/nx
dy = width /ny

print("dx",dx,dy)

#==============================================================================
print("PyFEM Plate mesh generator\n")
print("A mesh with the following parameters is created:\n")
print("  Plate length              %6.4e" %(length))
print("  Plate width               %6.4e" %(width))
print("  Element length (dx)       %6.4e" %(dx))
print("  Element length (dy)       %6.4e" %(dy))

f = open(filename,'w')

x0 = 0.0
y0 = 0.0

nodeID = 1

f.write("<Nodes>\n")

y = y0
for iy in range(ny+1):
  x = x0
  for ix in range(nx+1):
    f.write("  %4d %12.5e %12.5e ;\n" %(nodeID,x,y))
    nodeID += 1
    x += dx
  y += dy
  
f.write("</Nodes>\n\n")  

f.write("<Elements>\n")

elemID = 1

for iy in range(ny):
  i1 = iy * ( nx+1) + 1
  for ix in range(nx):
    i2 = i1 + ix
    f.write("  %4d 'PlateElem' %4d %4d %4d %4d ;\n" %(elemID,i2,i2+1,i2+nx+2,i2+nx+1))
    elemID += 1
          
f.write("</Elements>\n\n")      

f.write("<NodeGroup name = 'x0'>\n")
f.write("  { ")
for i in range(0,ny+1):
  f.write("%4d " %(i*(nx+1)+1))
f.write("  }\n")
f.write("</NodeGroup >\n\n")

f.write("<NodeGroup name = 'x1'>\n")
f.write("  { ")
for i in range(0,ny+1):
  f.write("%4d " %(i*(nx+1)+1+nx))
f.write("  } \n")
f.write("</NodeGroup >\n\n")

f.write("<NodeGroup name = 'y0'>\n")
f.write("  { ")
for i in range(1,nx+2):
  f.write("%4d " %(i))
f.write("  }\n")
f.write("</NodeGroup >\n\n")

f.write("<NodeGroup name = 'y1'>\n")
f.write("  { ")
for i in range(1,nx+2):
  f.write("%4d " %((nx+1)*ny+i))
f.write("  } \n")
f.write("</NodeGroup >\n\n")

f.write("<NodeConstraints>\n")
f.write(" u['x0'] = 0.0;\n")
f.write(" v['x0'] = 0.0;\n")
f.write(" w['x0'] = 0.0;\n")
f.write(" u['x1'] = 0.0;\n")
f.write(" v['x1'] = 0.0;\n")
f.write(" w['x1'] = 0.0;\n")
f.write(" u['y0'] = 0.0;\n")
f.write(" v['y0'] = 0.0;\n")
f.write(" w['y0'] = 0.0;\n")
f.write(" u['y1'] = 0.0;\n")
f.write(" v['y1'] = 0.0;\n")
f.write(" w['y1'] = 0.0;\n")
f.write("</NodeConstraints>\n\n")

f.write("<ExternalForces>\n")
f.write(" w[nodenumber] = -1;   // Add correct nodenumber and magnitude\n")
f.write("</ExternalForces>\n")
