function Q = ventilacion_t(t,Q_cerrado,Q_ventanas,Q_total)

  % Ventilacion escalonada del aula.
  %
  % 0 - 13 min:  Puertas y ventanas cerradas.
  % 13 - 40 min: Ventanas abiertas.
  % 40 - 73 min: Puertas y ventanas cerradas.
  % 73 - 90 min: Puertas y ventanas abiertas.

  if t < 13

    Q = Q_cerrado;

  elseif t < 40

    Q = Q_ventanas;

  elseif t < 73

    Q = Q_cerrado;

  else

    Q = Q_total;

  end

end

