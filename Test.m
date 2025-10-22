clc
clear


linkLengths = [0.2294,0.1082,0.2766,0.2821];  % Initial guess for dimensions
lb = [205.4,189.6,410.8,711];             % Lower bounds
ub = [520,480,1040,1800];       % Upper bounds
[dz, r] = ConvexWorkspaceComputation(linkLengths)
