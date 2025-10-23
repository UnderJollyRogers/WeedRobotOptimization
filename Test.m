clc
clear


linkLengths = [0.229400000000000,0.108200000000000,0.261092704844679,0.301112862333953];  % Initial guess for dimensions
lb = [205.4,189.6,410.8,711];             % Lower bounds
ub = [520,480,1040,1800];       % Upper bounds
[dz, r] = ConvexWorkspaceComputation(linkLengths)
