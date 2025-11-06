clc
clear


linkLengths = [0.2294 0.1082 0.287780011578225 0.431670017367337]*1000;  % Initial guess for dimensions
[dz, r] = ConvexWorkspaceComputation(linkLengths)
