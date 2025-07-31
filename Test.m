clc
clear


linkLengths = [520,1.896000000000000e+02,411,711];  % Initial guess for dimensions
lb = [205.4,189.6,410.8,711];             % Lower bounds
ub = [520,480,1040,1800];       % Upper bounds
[dz, r] = ConvexWorkspaceComputation(linkLengths)
