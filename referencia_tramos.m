function C = referencia_tramos(t,C0,G,V,Cext,cortes,caudales)

  % Solucion analitica de referencia por tramos.
  %
  % Cada intervalo presenta un caudal constante.
  % La concentracion final de un intervalo se utiliza
  % como condicion inicial del siguiente.
  %
  % Esta solucion se utiliza exclusivamente para
  % evaluar los errores de los metodos numericos.

  n_tramos = length(caudales);

  % Concentracion inicial de cada tramo
  C_inicio = zeros(1,n_tramos+1);
  C_inicio(1) = C0;

  % Calculo de las concentraciones en los cambios
  for i = 1:n_tramos

    dt = cortes(i+1)-cortes(i);
    Q = caudales(i);

    if Q == 0

      C_inicio(i+1) = C_inicio(i)+(G/V)*dt;

    else

      Ceq = Cext+G/Q;

      C_inicio(i+1) = Ceq+(C_inicio(i)-Ceq)* ...
                        exp(-(Q/V)*dt);

    end

  end

  % Evaluacion de la solucion en los tiempos solicitados
  C = NaN(size(t));

  for i = 1:n_tramos

    indices = (t>=cortes(i) & t<=cortes(i+1));

    dt = t(indices)-cortes(i);
    Q = caudales(i);

    if Q == 0

      C(indices) = C_inicio(i)+(G/V)*dt;

    else

      Ceq = Cext+G/Q;

      C(indices) = Ceq+(C_inicio(i)-Ceq).* ...
                   exp(-(Q/V)*dt);

    end

  end

end

