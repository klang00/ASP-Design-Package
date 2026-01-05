% CorrectStructure adjusts the spatial configuration of a sphere-based structure
% to ensure physical connectivity and avoid overlaps that would corrupt scattering simulations.
%
% Inputs:
%   vars         - Optimization variable vector encoding sphere centers and diameters.
%   materials    - Material properties used in the scattering simulation.
%   Einc         - Incident field parameters for the simulation.
%   eps_back     - Background permittivity (overridden to 1 internally).
%   sub          - Substrate properties or configuration.
%   N            - Number of spheres in the structure.
%   whatIsVariable - Logical array indicating which parameters are variable.
%   z_coord      - Fixed z-coordinate for spheres bound to the substrate.
%   targetAngle  - Desired scattering angle or orientation constraint.
%   fixedDia     - Fixed diameter of spheres (in meters).
%   plotField    - Flag to enable field visualization.
%   textOutput   - Flag to enable textual output from the simulation.
%   comp         - Computational configuration or solver settings.
%   w1, w2       - Weighting parameters for the cost function.
%
% Output:
%   newVars      - Updated optimization variable vector with corrected sphere positions.
%
% Method:
%   - Unpacks the optimization variables into sphere centers and diameters.
%   - Computes connectivity cost using `ConnectivityCost`, which penalizes overlaps and rewards feasible binding.
%   - Constructs a graph of sphere connectivity and visualizes it in 3D.
%   - Identifies spheres bound to the substrate and resets their z-coordinate.
%   - Iteratively adjusts positions of connected spheres to enforce minimum separation:
%       - For each connected pair, the vector between centers is scaled to match the required separation
%         (fixed diameter + functionalization gap).
%       - Updates the configuration and evaluates the scattering cost after each adjustment.
%   - Repackages the corrected structure into the optimization variable format.
%
% Notes:
%   - All spatial units are in meters; visualization is scaled to microns for clarity.
%   - The functionalization gap (`pGap`) ensures chemical binding feasibility and prevents non-physical overlaps.
%   - This function is essential for preconditioning structures before
%   testing their performance.
%   - Achieving a fully connected structure will require multiple run throughs of this function

function [newVars] = CorrectStructure(vars, materials, Einc, eps_back, sub, N, ...
    whatIsVariable, z_coord, targetAngle, fixedDia, plotField, textOutput, comp,w1,w2)

eps_back = 1;
pGap = 5e-9;
[centers,diameters] = UnpackOptimVars(vars, N, whatIsVariable, z_coord, fixedDia);

[cost, Data] = ConnectivityCost(centers,diameters,N,5e-9);

Is = Data.Is;
Im = Data.Im;
Weight = Data.weights;
Isn = [0 Is'];
Edge = Isn(Im);
Nodes = Data.Nodes;
cMap = interp1([0;1],[0 1 0; 1 0 0],linspace(0,1,256));

cs = cMap(round(Weight./max(Weight) .*255) + 1,:);
xData = [0; centers(:,1)].*1e6;
yData = [0; centers(:,2)].*1e6;
zData = [0; centers(:,3)].*1e6;




figure;
G = graph(Edge+1,Is'+1,[],Nodes);
h = plot(G,'XData',xData','YData',yData','ZData',zData','EdgeColor',cs);
set(h,'MarkerSize',5,'NodeColor','red');
set(h,'LineWidth',2);
set(h,'NodeFontSize',15);
xlabel('X (\mum)');
ylabel('Y (\mum)');
zlabel('Z (\mum)');



baseIs = Is(Edge ==0);
centers(baseIs,3) = z_coord;

currVars = PackOptimVars(centers,diameters,N,whatIsVariable);

%costCurr = CostFuncASP03(currVars, materials, Einc, eps_back, sub, N, ...
%    whatIsVariable, z_coord, fixedDia, plotField, textOutput, comp,w1(1),w2(1),);
parts = 1:N;
parts = parts(Edge~=0);

for k = parts
    DiffVec = centers(Is(k),:) - centers(Edge(k),:);
    NewVec = DiffVec.* ((fixedDia + pGap)./sqrt(sum(DiffVec.^2)));
    centers(Is(k),:) = centers(Edge(k),:) + NewVec;

    currVars = PackOptimVars(centers,diameters,N,whatIsVariable);

    %costCurr = CostFuncASP03(currVars, materials, Einc, eps_back, sub, N, ...
        %whatIsVariable, z_coord, targetAngle, fixedDia, plotField, textOutput, comp,w1(1),w2(1));
end



newVars = PackOptimVars(centers,diameters,N,whatIsVariable);


end