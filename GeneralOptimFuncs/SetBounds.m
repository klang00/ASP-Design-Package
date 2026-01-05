% SetBounds defines lower/upper bounds and typical values for optimization
% variables describing particle positions and diameters.
%
% Inputs:
%   N              - Number of particles.
%   whatIsVariable - String specifying optimization mode:
%                      '3DMultiDiameter'   : particles move in 3D, diameters vary
%                      '3DFixedDiameter'   : particles move in 3D, diameters fixed
%                      '2DMultiDiameter'   : particles move in 2D (x,y), diameters vary
%                      '2DSingleDiameter'  : particles move in 2D, all share one variable diameter
%                      '2DFixedDiameter'   : particles move in 2D, diameters fixed
%   xfov, yfov     - Field of view extents in x and y (meters).
%   zfov           - Field of view extent in z (meters).
%   zmin           - Minimum z-coordinate allowed (meters).
%   dmin, dmax     - Minimum and maximum particle diameters (meters).
%
% Outputs:
%   lb        - Vector of lower bounds for optimization variables (nanometers).
%   ub        - Vector of upper bounds for optimization variables (nanometers).
%   typicalx  - Vector of typical values for optimization variables (nanometers).
%
% Method:
%   - Constructs bounds depending on the optimization mode:
%       * Position bounds set by field of view (±xfov/2, ±yfov/2, zmin→zmin+zfov).
%       * Diameter bounds set by dmin and dmax when variable.
%   - Typical values initialized to 1e-7 m for all variables.
%   - Converts all bounds and typical values from meters to nanometers.
%
% Notes:
%   - Ensures optimization variables remain physically meaningful.
%   - Supports both 2D and 3D particle placement scenarios with fixed or variable diameters.
function [lb,ub,typicalx] = SetBounds(N, whatIsVariable, xfov, yfov, zfov, zmin, dmin, dmax)

switch whatIsVariable
    case '3DMultiDiameter' %particles can move in 3D and diameters can vary
        %Lower bounds on optimVars:
        lb = zeros(1,4*N);
        lb(1:N) = -xfov/2; %x-coords
        lb(N+1:2*N) = -yfov/2; %y-coords
        lb(2*N+1:3*N) = zmin; %z-coords
        lb(3*N+1:4*N) = dmin; %diameters

        %Upper bounds on optimVars:
        ub = zeros(1,4*N);
        ub(1:N) = xfov/2;
        ub(N+1:2*N) = yfov/2;
        ub(2*N+1:3*N) = zmin+zfov;
        ub(3*N+1:4*N) = dmax; %diameters
        
        %Typical values:
        typicalx = 1e-7 * ones([1,4*N]);
    case '3DFixedDiameter' %particles can move in 3D and diameters are all fixed
        %Lower bounds on optimVars:
        lb = zeros(1,3*N);
        lb(1:N) = -xfov/2; %x-coords
        lb(N+1:2*N) = -yfov/2; %y-coords
        lb(2*N+1:3*N) = zmin; %z-coords
        
        %Upper bounds on optimVars:
        ub = zeros(1,3*N);
        ub(1:N) = xfov/2;
        ub(N+1:2*N) = yfov/2;
        ub(2*N+1:3*N) = zmin+zfov;
                
        %Typical values:
        typicalx = 1e-7 * ones([1,3*N]);
    case '2DMultiDiameter' %particles can move in x and y, diameters can vary
        %Lower bounds on optimVars:
        lb = zeros(1,3*N);
        lb(1:N) = -xfov/2; %x-coords
        lb(N+1:2*N) = -yfov/2; %y-coords
        lb(2*N+1:3*N) = dmin; %diameters

        %Upper bounds on optimVars:
        ub = zeros(1,3*N);
        ub(1:N) = xfov/2;
        ub(N+1:2*N) = yfov/2;
        ub(2*N+1:3*N) = dmax; %diameters
        
        %Typical values:
        typicalx = 1e-7 * ones([1,3*N]);
    case '2DSingleDiameter' %particles can move in x and y, all particles have the same (variable) diameter
        %Lower bounds on optimVars:
        lb = zeros(1,2*N+1);
        lb(1:N) = -xfov/2; %x-coords
        lb(N+1:2*N) = -yfov/2; %y-coords
        lb(2*N+1) = dmin; %diameters

        %Upper bounds on optimVars:
        ub = zeros(1,2*N+1);
        ub(1:N) = xfov/2;
        ub(N+1:2*N) = yfov/2;
        ub(2*N+1) = dmax; %diameters
        
        %Typical values:
        typicalx = 1e-7 * ones([1,2*N+1]);
    case '2DFixedDiameter' %particles can move in x and y, all particles have the same (fixed) diameter
        %Lower bounds on optimVars:
        lb = zeros(1,2*N);
        lb(1:N) = -xfov/2; %x-coords
        lb(N+1:2*N) = -yfov/2; %y-coords

        %Upper bounds on optimVars:
        ub = zeros(1,2*N);
        ub(1:N) = xfov/2;
        ub(N+1:2*N) = yfov/2;
        
        %Typical values:
        typicalx = 1e-7 * ones([1,2*N]);
        
    otherwise
        error('Unknown whatIsVariable');
end

%Convert units from m to nm:
lb = lb*1e9;
ub = ub*1e9;
typicalx = typicalx*1e9;