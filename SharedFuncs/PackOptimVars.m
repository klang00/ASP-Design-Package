%vars is the vector of optimization variables
%N is the number of particles

%centers is an N x 3 matrix of (x,y,z) particle coordinates (in m)
%diameters is a vector with the diameter of all particles (not a cell
%array)

function vars = PackOptimVars(centers, diameters, N, whatIsVariable)

%Diameters is a cell array when nanoshells are involved.
%Note that this pack function only packs the outer diameter of each
%particle, and the inner diameter is lost.
if iscell(diameters)
    diameters_cell = diameters;
    diameters = zeros(1,N);
    for p=1:N
        diameters(p) = diameters_cell{p}(end);
    end
end

%Deduce optimization variables based on their number
switch whatIsVariable
    case '3DMultiDiameter' %particles can move in 3D and diameters can vary
        vars = zeros(1,4*N);
        vars(1 : N) = centers(:,1);
        vars(N+1 : 2*N) = centers(:,2);
        vars(2*N+1 : 3*N) = centers(:,3);
        vars(3*N+1 : end) = diameters;
%         vars(3*N+1 : end) = cell2mat(diameters);
    case '3DFixedDiameter' %particles can move in 3D and diameters are all fixed
        vars = zeros(1,3*N);
        vars(1 : N) = centers(:,1);
        vars(N+1 : 2*N) = centers(:,2);
        vars(2*N+1 : 3*N) = centers(:,3);
    case '2DMultiDiameter' %particles can move in x and y, diameters can vary
        vars = zeros(1,3*N);
        vars(1 : N) = centers(:,1);
        vars(N+1 : 2*N) = centers(:,2);
        vars(2*N+1 : end) = diameters;
%         vars(2*N+1 : end) = cell2mat(diameters);
    case '2DSingleDiameter' %particles can move in x and y, all particles have the same diameter
        vars = zeros(1,2*N+1);
        vars(1 : N) = centers(:,1);
        vars(N+1 : 2*N) = centers(:,2);
        vars(2*N+1) = diameters(1);
    case '2DFixedDiameter' %particles can move in x and y, diameter cannot change
        vars = zeros(1,2*N);
        vars(1 : N) = centers(:,1);
        vars(N+1 : 2*N) = centers(:,2);
    otherwise
        error('Unknown whatIsVariable');
end

vars = vars*1e9; %Convert all units to nm