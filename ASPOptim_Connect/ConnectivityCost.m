% ConnectivityCost computes the connectivity cost for a structure of spheres
% based on their spatial arrangement and physical binding constraints.
%
% Inputs:
%   centers - Nx3 matrix of sphere center coordinates in meters.
%   Dias    - 1xN vector of sphere diameters in meters.
%   N       - Integer specifying the number of spheres in the structure.
%   pGap    - Scalar or vector specifying the physical gap (in meters) required between spheres
%             to accommodate the chemical functionalizing layer that enables binding.
%
% Outputs:
%   cost    - Scalar representing the average connectivity cost across all spheres.
%   Data    - (Optional) Struct containing intermediate results:
%               .err     - Minimum deviation from optimal binding distance per sphere.
%               .weights - Weighted cost contributions per sphere.
%               .Is      - Sorted index matrix used for connectivity evaluation.
%               .Im      - Indices of minimum cost connections.
%               .Nodes   - Cell array of sphere labels used in graph construction.
%
% Method:
%   - Computes pairwise Euclidean distances between sphere centers.
%   - Constructs a cost matrix (Wmat) representing deviation from optimal binding distance,
%     where the optimal distance between two spheres is half the sum of their diameters plus the required gap.
%   - Sorts the cost matrix and selects the best binding candidate for each sphere.
%   - Applies a nonlinear penalty function to each deviation:
%       w(n) = a*(w1(n) + b/(2a))^2 + exp(-b*w1(n)) - b^2/(4a) - 1
%     where a and b are tunable parameters controlling the shape of the cost curve.
%
% Physical Motivation:
%   - The penalty function encourages proper connectivity between spheres while strongly penalizing overlaps.
%     Overlapping spheres lead to non-physical results in downstream scattering simulations, so the cost function
%     is designed to assign steep penalties to configurations where the center-to-center distance is less than
%     the required separation (diameter + gap).
%
% Notes:
%   - All input positions and distance are in units of meters
%   - This function is useful for optimizing self-assembling nanostructures, colloidal systems,
%     or molecular architectures with steric and surface functionalization constraints.
function [cost,Data] = ConnectivityCost(centers,Dias,N,pGap)

Xmat = repmat(centers(:,1),1,N);
Ymat = repmat(centers(:,2),1,N);
Zmat = repmat(centers(:,3),1,N);

Distance = sqrt((Xmat-Xmat').^2 + (Ymat-Ymat').^2 + (Zmat-Zmat').^2);
Dcomp = Distance;
Dcomp(Dcomp == 0) = nan;
Wmat = (([centers(:,3) Dcomp] - Dias'./2 - pGap) - [0 Dias./2])./Dias'; % Distance to optimal

[Sorted, Is] = sortrows(Wmat);
Isn = [0 Is'];
Nodes = cell(1,N+1);
Nodes{1} = 's';


a = 1; b = 30;
for n = 1:N
    [w1(n),Im(n)] = min(Sorted(n,[1;Is(1:n)+1]));
    w(n) = a.*(w1(n) + b./(2.*a)).^2 + exp(-b.*w1(n)) - b.^2./(4.*a) - 1;
    Nodes{n+1} = num2str(n);
end

if nargout > 1
    Data.err = w1;
    Data.weights = w;
    Data.Is = Is;
    Data.Im = Im;
    Data.Nodes = Nodes;
end

cost = sum(w)./N;

end