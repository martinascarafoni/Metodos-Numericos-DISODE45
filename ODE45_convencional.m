function [t,y,info] = ODE45_convencional(fnom,a,b,y0,RelTol,AbsTol)

% Metodo Runge-Kutta adaptativo (ode45).
%
% ENTRADA
% fnom   : funcion que define la EDO
% a,b    : intervalo de integracion
% y0     : condicion inicial
% RelTol : tolerancia relativa
% AbsTol : tolerancia absoluta
%
% SALIDA
% t      : vector de tiempos
% y      : solucion aproximada
% info   : estadisticas del metodo
%
% No se incorpora deteccion explicita de eventos.
%
% Para comparar con RK45-DE se utilizan el mismo
% paso inicial y el mismo paso maximo.

% Opciones del metodo
opciones = odeset('RelTol',RelTol, ...
                  'AbsTol',AbsTol, ...
                  'InitialStep',1, ...
                  'MaxStep',10, ...
                  'Stats','on');

% Resolucion con estadisticas
sol = ode45(fnom,[a b],y0,opciones);

% Vectores de salida
t = sol.x(:)';
y = sol.y(:)';

% Estadisticas de la integracion
info.pasosAceptados = sol.stats.nsteps;
info.pasosRechazados = sol.stats.nfailed;
info.evaluaciones = sol.stats.nfevals;

end

