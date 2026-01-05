% PlotStructure visualizes the current particle configuration during optimization.
%
% Inputs:
%   vars          - Optimization variable vector encoding particle centers and diameters.
%   optimValues   - Struct of optimization progress values (unused here, but required by fmincon callbacks).
%   state         - Current state of the optimizer (unused here).
%   materials     - Cell array of material names for each particle (e.g., 'gold', 'silver').
%   N             - Number of particles.
%   whatIsVariable- String specifying optimization mode (e.g., '3DFixedDiameter').
%   fixedDia      - Fixed particle diameter (meters), if applicable.
%   xfov, yfov    - Field of view extents in x and y (meters).
%   zfov          - Field of view extent in z (meters).
%   zmin          - Minimum z-coordinate allowed (meters).
%   useConnectivity - Boolean flag; if true, also plot connectivity graph.
%
% Outputs:
%   stop          - Boolean flag for optimization callback (always false here).
%
% Method:
%   - Unpacks optimization variables into particle centers and diameters.
%   - Plots each particle as a sphere in 3D space, scaled to microns.
%   - Assigns colors based on material type (gold, silver, polystyrene, or default gray).
%   - Sets axis limits based on field of view or particle extents.
%   - Labels axes in microns.
%   - If useConnectivity is true:
%       * Computes connectivity using ConnectivityCost.
%       * Builds a graph of particle connections.
%       * Plots the connectivity graph with labeled nodes and edges.
%
% Notes:
%   - Designed for use as an output function in optimization routines (e.g., fmincon).
%   - Provides both geometric visualization and optional connectivity diagnostics.
%   - All spatial units are converted to microns for plotting clarity.

function stop = PlotStructure(vars, optimValues, state, materials, N, ...
    whatIsVariable, fixedDia, xfov,yfov,zfov,zmin,useConnectivity)

[centers,diameters] = UnpackOptimVars(vars, N, whatIsVariable, zmin, fixedDia);

figure(12);
[xp,yp,zp] = sphere(10);
for p=1:N
    rad = diameters(p)/2*1e6;
    switch materials{p}
        case 'gold'
            colo = [.7,.7,0];
        case 'silver'
            colo = [.7,.7,.8];
        case 'polystyrene'
            colo = [.3,.3,1];
        otherwise
            colo = [.4,.4,.4];
            %error('Material color not defined.');
    end
%     end
    surf(xp*rad + centers(p,1)*1e6, yp*rad + centers(p,2)*1e6, zp*rad + centers(p,3)*1e6, ...
        'FaceColor',colo,'EdgeColor',.5*[1,1,1],'EdgeAlpha',.2);
    if p==1
        axis equal;
        if isempty(xfov)
            xlim(1e6*[min(centers(:,1))-max(diameters), ...
                max(centers(:,1))+max(diameters)]);
            ylim(1e6*[min(centers(:,2))-max(diameters), ...
                max(centers(:,2))+max(diameters)]);
            zlim(1e6*[min(centers(:,3))-max(diameters), ...
                max(centers(:,3))+max(diameters)]);
        else
            xlim((xfov+max(diameters))*1e6/2 * [-1,1]);
            ylim((yfov+max(diameters))*1e6/2 * [-1,1]);
            zlim(1e6 * [zmin-max(diameters),zmin+zfov+max(diameters)]);
        end
        hold on;
    end
end
hold off;
xlabel('x (\mum)'); ylabel('y (\mum)'); zlabel('z (\mum)');

if useConnectivity

    [~, Data] = ConnectivityCost(centers,diameters,N,5e-9);
    
    Is = Data.Is;
    Im = Data.Im;
    Isn = [0 Is'];
    Edge = Isn(Im);
    Nodes = Data.Nodes;
    
    figure(8);
    G = graph(Edge+1,Is'+1,[],Nodes);
     h = plot(G);
    set(h,'MarkerSize',5,'NodeColor','red');
    set(h,'LineWidth',2,'EdgeColor','black');
    set(h,'NodeFontSize',15);
    set(gca,'ydir','reverse');
end

stop = false;