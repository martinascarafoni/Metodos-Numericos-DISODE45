function [value,isterminal,direction] = switch_CO2(t,C,t_eventos)

% Funcion de deteccion de discontinuidades del modelo de CO2.
%
% ENTRADA:
% t         : tiempo actual
% C         : concentracion actual de CO2
% t_eventos : instantes de discontinuidad
%
% SALIDA:
% value      : valores de las funciones de deteccion
% isterminal : indica si debe finalizar la integracion
% direction  : sentido de cruce de cada discontinuidad

value = t - t_eventos(:);

isterminal = zeros(size(value));

direction = ones(size(value));

end
