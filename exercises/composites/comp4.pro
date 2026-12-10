input = "mesh.dat";

PlateElem =
{
  type = "Plate";

  materials = [ "UD" , "woven" ];

  layers = ["lwoven","l0","l90","l0","l90","l90","l0","l90","l0","lwoven"];

  UD =
  {
    E1   = 130000.0;
    E2   = 7220.0;
    nu12 = 0.337;
    G12  = 4230.0;
    rho  = 1600.0;
  };

  woven =
  {
    E1   = 62450.0;
    E2   = 62450.0;
    nu12 = 0.037;
    G12  = 3710.0;
    rho  = 1600.0;
  };

  lwoven = 
  {
    material   = "woven";
    theta      = 0.;
    thickness  = 0.22;
  };

  l0 = 
  {
    material   = "UD";
    theta      = 0.;
    thickness  = 0.2;
  };  

  l90 = 
  {
    material   = "UD";
    theta      = 90.;
    thickness  = 0.2;
  };
};

solver =
{
  type = "LinearSolver";
};

outputModules = ["vtk","output"];

vtk =
{
  type = "MeshWriter";

  interval = 1;
};

output =
{
  type = "OutputWriter";

  onScreen = true;
};
