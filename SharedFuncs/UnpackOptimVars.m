%vars is the vector of optimization variables
%N is the number of particles

%centers is an N x 3 matrix of (x,y,z) particle coordinates
%diameters is a vector with the diameter of all particles (not a cell
%array)

%z-coord gives z coordinates of particles, if they are not being optimized

function [centers,diameters] = UnpackOptimVars(vars, N, whatIsVariable, z_coord, fixedDia)

%Deduce optimization variables based on their number
centers = zeros(N,3);
switch whatIsVariable
    case '3DMultiDiameter' %particles can move in 3D and diameters can vary        
        centers(:,1) = vars(1 : N);
        centers(:,2) = vars(N+1 : 2*N);
        centers(:,3) = vars(2*N+1 : 3*N);
        diameters = vars(3*N+1 : end);
    case '3DFixedDiameter' %particles can move in 3D and diameters cannot vary
        centers(:,1) = vars(1 : N);
        centers(:,2) = vars(N+1 : 2*N);
        centers(:,3) = vars(2*N+1 : 3*N);
        diameters = fixedDia.*ones([1,N]);
    case '2DMultiDiameter' %particles can move in x and y, diameters can vary
        centers(:,1) = vars(1 : N);
        centers(:,2) = vars(N+1 : 2*N);
        centers(:,3) = z_coord*ones(N,1); %z-coord of all particles is zero
        diameters = vars(2*N+1 : end);
    case '2DSingleDiameter' %particles can move in x and y, and all diameters are the same
        centers(:,1) = vars(1 : N);
        centers(:,2) = vars(N+1 : 2*N);
        centers(:,3) = z_coord*ones(N,1); %z-coord of all particles is zero
        diameters = vars(end) * ones([1,N]) * 1e-9;
    case '2DFixedDiameter' %particles can move in x and y; diameters are fixed
        centers(:,1) = vars(1 : N);
        centers(:,2) = vars(N+1 : 2*N);
        centers(:,3) = z_coord*ones(N,1); %z-coord of all particles is zero
        diameters = fixedDia*ones([1,N]);
    otherwise
        error('Unexpected number of variables given number of particles.');
end
centers = centers *1e-9; %Convert units from nm to m.
% switch length(vars)
%     case 4*N %particles can move in 3D and diameters can vary        
%         centers(:,1) = vars(1 : N);
%         centers(:,2) = vars(N+1 : 2*N);
%         centers(:,3) = vars(2*N+1 : 3*N);
%         diameters = vars(3*N+1 : end);
%     case 3*N %particles can move in x and y, diameters can vary
%         centers(:,1) = vars(1 : N);
%         centers(:,2) = vars(N+1 : 2*N);
%         centers(:,3) = z_coord*ones(N,1); %z-coord of all particles is zero
%         diameters = vars(2*N+1 : end);
%     case 2*N+1 %particles can move in x and y, and all diameters are the same
%         centers(:,1) = vars(1 : N);
%         centers(:,2) = vars(N+1 : 2*N);
%         centers(:,3) = z_coord*ones(N,1); %z-coord of all particles is zero
%         diameters = vars(end) * ones([1,N]);
% %     case 2*N %particles can move in x and y; diameters are fixed
% %         centers(:,1) = vars(1 : N);
% %         centers(:,2) = vars(N+1 : 2*N);
% %         centers(:,3) = z_coord*ones(N,1); %z-coord of all particles is zero
% %         diameters = 
%     otherwise
%         error('Unexpected number of variables given number of particles.');
% end
