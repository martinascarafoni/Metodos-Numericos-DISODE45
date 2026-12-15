%% DEFINITIVO

%% ============================================================
%% SIMULACION DE CO2 EN UN AULA CON DISCONTINUIDADES
%% TRABAJO PRACTICO - METODOS NUMERICOS
%% ============================================================

% OBJETIVO GENERAL
%
% Analizar el comportamiento de distintos metodos
% numericos ante discontinuidades en un modelo de
% concentracion de CO2 en un aula.
%
% Se busca estudiar las dificultades que presentan
% los metodos convencionales ante cambios bruscos
% en la ecuacion diferencial y evaluar las ventajas
% de utilizar un metodo diseñado especificamente
% para el tratamiento de discontinuidades: DISODE45.
%
% Se analizan la precision numerica, el tamaño de
% paso y el costo computacional de cada metodo.
%
% El estudio se desarrolla en cuatro etapas:
%
% ETAPA 1: MODELO MATEMATICO
% Formulacion de la EDO a partir de un balance de materia.
% Incorporacion de cambios discontinuos de ventilacion.
% Obtencion de la solucion analitica por tramos.
%
% ETAPA 2: METODOS NUMERICOS CONVENCIONALES
% Resolucion mediante Euler, Heun, RK4 y ode45.
% Analisis de su comportamiento ante discontinuidades.
%
% ETAPA 3: METODO DISODE45
% Aplicacion del metodo desarrollado para la resolucion
% de ecuaciones diferenciales con discontinuidades.
% Analisis de la deteccion y localizacion de los saltos
% y de la adaptacion del proceso de integracion.
%
% ETAPA 4: COMPARACION Y VALIDACION
% Comparacion de los metodos con la solucion analitica.
% Analisis de precision y costo computacional.
% Comparacion del modelo con los datos experimentales.
% Evaluacion de las ventajas y limitaciones de DISODE45
% frente a las discontinuidades.

clear all;
close all;
clc;

disp('============================================================')
disp(' SIMULACION DE CO2 EN UN AULA CON DISCONTINUIDADES')
disp('============================================================')
disp(' Trabajo Practico - Metodos Numericos')
disp(' ')


%% ============================================================
%% 2. DATOS DEL EXPERIMENTO
%% ============================================================

% Se utilizan los datos del articulo cientifico:
% "Natural Ventilation Characterization in a Classroom
% under Different Scenarios".
%
% El experimento estudia la evolucion de la concentracion
% de CO2 durante 90 minutos, considerando diferentes
% condiciones de ventilacion.
%
% Se identifican tres instantes de cambio en las
% condiciones de ventilacion, que se representan como
% discontinuidades en la ecuacion diferencial.

% Volumen del aula
V = 242.35;             % [m3]

% Cantidad de ocupantes
N = 15;                 % [personas]

% Concentracion inicial de CO2
C0 = 904;               % [ppm]

% Intervalo de simulacion
a = 0;                  % [min]
b = 90;                 % [min]

% Instantes de cambio en la ventilacion
t_eventos = [13 40 73];  % [min]

% Estos tiempos se utilizan para construir la solucion
% analitica por tramos e identificar las discontinuidades
% en el analisis de los resultados.

% ------------------------------------------------------------
% DATOS EXPERIMENTALES DEL ARTICULO
% ------------------------------------------------------------

% Tiempos de medicion seleccionados
t_exp = [0 13 40 73 90];         % [min]

% Concentraciones de CO2 correspondientes
C_exp = [904 1140 535 1070 546]; % [ppm]

% Los valores de 535 y 546 ppm son aproximados,
% segun los resultados descritos en el articulo.

% ------------------------------------------------------------
% PRESENTACION DE LOS DATOS
% ------------------------------------------------------------

disp(' ')
disp('============================================================')
disp(' DATOS DEL EXPERIMENTO')
disp('============================================================')

fprintf('Volumen del aula:          %.2f m3\n',V)
fprintf('Numero de ocupantes:       %d personas\n',N)
fprintf('Concentracion inicial:     %.2f ppm\n',C0)
fprintf('Tiempo de simulacion:      %.2f min\n',b-a)

fprintf('Instantes de cambio:      ')
fprintf(' %.0f',t_eventos)
fprintf(' min\n')

disp('============================================================')



%% ============================================================
%% 3. CALCULO DE LA GENERACION DE CO2
%% ============================================================

% Se estima la generacion de CO2 utilizando los datos
% experimentales del primer intervalo del articulo.
%
% Durante los primeros 13 minutos:
% - Hay 15 ocupantes dentro del aula.
% - Las puertas y ventanas permanecen cerradas.
% - La concentracion aumenta de 904 a 1140 ppm.
%
% Suponiendo una ventilacion despreciable (Q = 0),
% el balance de materia se reduce a:
%
% dC/dt = G/V
%
% Despejando la generacion total:
%
% G = V*(Delta C/Delta t)

% Intervalo experimental utilizado
delta_t = t_exp(2)-t_exp(1);     % [min]

% Variacion de la concentracion
delta_C = C_exp(2)-C_exp(1);     % [ppm]

% Tasa de aumento de concentracion
pendiente = delta_C/delta_t;     % [ppm/min]

% Generacion total de CO2
G = V*pendiente;                % [ppm*m3/min]

% Generacion por persona
g = G/N;                        % [ppm*m3/(min*persona)]

% Conversion a litros por minuto por persona
g_Lmin = g/1000;                % [L/(min*persona)]

% ------------------------------------------------------------
% PRESENTACION DE RESULTADOS
% ------------------------------------------------------------

disp(' ')
disp('============================================================')
disp(' GENERACION DE CO2 POR LOS OCUPANTES')
disp('============================================================')

fprintf('Intervalo experimental:     %.0f - %.0f min\n', ...
        t_exp(1),t_exp(2))
fprintf('Aumento de concentracion:    %.2f ppm\n',delta_C)
fprintf('Tasa de aumento de CO2:      %.2f ppm/min\n',pendiente)

disp('------------------------------------------------------------')

fprintf('Generacion total:           %.2f ppm*m3/min\n',G)
fprintf('Generacion por persona:      %.4f L/(min*persona)\n',g_Lmin)

disp('============================================================')



%% ============================================================
%% 4. CALCULO DE LOS CAUDALES DE VENTILACION
%% ============================================================

% Los caudales de ventilacion se estiman a partir
% del balance de CO2, utilizando las concentraciones
% iniciales y finales de cada periodo de ventilacion.
%
% Para un caudal constante y Q > 0, la solucion
% analitica del balance de materia es:
%
% C(t) = Cext + G/Q + (Ci-Cext-G/Q)*exp(-Q*t/V)
%
% Mediante fzero se determina el caudal Q que permite
% reproducir la concentracion final experimental.
%
% Los caudales obtenidos son estimaciones del modelo,
% no mediciones directas del articulo.

% Concentracion exterior supuesta
Cext = 420;                  % [ppm]

% Area total de las seis ventanas
A_ventanas = 6*0.685*1.175;   % [m2]

% Ventilacion despreciable con todo cerrado
Q_cerrado = 0;               % [m3/min]

% Solucion del balance con ventilacion constante
C_modelo = @(Q,Ci,dt) Cext + G/Q + ...
           (Ci-Cext-G/Q)*exp(-(Q/V)*dt);

% Duracion de los periodos de ventilacion
dt_ventanas = t_exp(3)-t_exp(2);  % [min]
dt_total = t_exp(5)-t_exp(4);     % [min]

% Caudal con ventanas abiertas (13 - 40 min)
Q_ventanas = fzero(@(Q) ...
    C_modelo(Q,C_exp(2),dt_ventanas)-C_exp(3),[0.1 200]);

% Caudal con puertas y ventanas abiertas (73 - 90 min)
Q_total = fzero(@(Q) ...
    C_modelo(Q,C_exp(4),dt_total)-C_exp(5),[0.1 200]);

% Velocidad equivalente a traves de las ventanas
v_equiv = Q_ventanas/(60*A_ventanas);  % [m/s]

% Funcion de ventilacion escalonada
Q_t = @(t) ventilacion_t(t,Q_cerrado,Q_ventanas,Q_total);

% ------------------------------------------------------------
% PRESENTACION DE RESULTADOS
% ------------------------------------------------------------

disp(' ')
disp('============================================================')
disp(' CAUDALES DE VENTILACION')
disp('============================================================')

fprintf('Concentracion exterior:     %.0f ppm\n',Cext)
fprintf('Area total de ventanas:     %.3f m2\n',A_ventanas)

disp('------------------------------------------------------------')

fprintf('%-15s %-23s %12s\n', ...
        'Tiempo [min]','Ventilacion','Q [m3/min]')

disp('------------------------------------------------------------')

fprintf('%-15s %-23s %12.3f\n', ...
        '0 - 13','Aula cerrada',Q_cerrado)

fprintf('%-15s %-23s %12.3f\n', ...
        '13 - 40','Ventanas abiertas',Q_ventanas)

fprintf('%-15s %-23s %12.3f\n', ...
        '40 - 73','Aula cerrada',Q_cerrado)

fprintf('%-15s %-23s %12.3f\n', ...
        '73 - 90','Todo abierto',Q_total)

disp('------------------------------------------------------------')

fprintf('Velocidad equivalente:      %.3f m/s\n',v_equiv)

disp('============================================================')



%% ============================================================
%% 5. FORMULACION DEL MODELO DIFERENCIAL
%% ============================================================

% Se plantea el balance de materia de CO2 en el aula,
% considerando una mezcla homogenea de aire.
%
% dC/dt = G/V + (Q(t)/V)*(Cext-C)
%
% La generacion de CO2 se considera constante,
% mientras que la ventilacion depende del tiempo.
%
% El caudal Q(t) cambia bruscamente en los minutos
% 13, 40 y 73, introduciendo discontinuidades en
% el segundo miembro de la ecuacion diferencial.
%
% La concentracion C(t) permanece continua, pero
% su derivada presenta cambios bruscos.
%
% Estas discontinuidades constituyen la principal
% dificultad numerica que se analiza en el trabajo.
%
% Se utiliza la funcion ventilacion_t.m para obtener
% el caudal correspondiente a cada instante.

% Ecuacion diferencial del modelo
f = @(t,C) G/V + (Q_t(t)/V)*(Cext-C);

% ------------------------------------------------------------
% PRESENTACION DEL MODELO
% ------------------------------------------------------------

disp(' ')
disp('============================================================')
disp(' MODELO DIFERENCIAL CON DISCONTINUIDADES')
disp('============================================================')

disp('Ecuacion diferencial:')
disp(' ')
disp('    dC/dt = G/V + (Q(t)/V)*(Cext-C)')
disp(' ')

disp('Caracteristicas del modelo:')
disp(' - Generacion de CO2 constante.')
disp(' - Ventilacion variable por tramos.')
disp(' - Concentracion continua.')
disp(' - Derivada discontinua.')

fprintf(' - Discontinuidades en t = ')
fprintf('%.0f ',t_eventos)
fprintf('min.\n')

disp('============================================================')



%% ============================================================
%% 6. SOLUCION ANALITICA DE REFERENCIA POR TRAMOS
%% ============================================================

% Se obtiene una solucion analitica por tramos,
% considerando los cambios de ventilacion.
%
% Dentro de cada intervalo, el caudal permanece
% constante y la EDO puede resolverse analiticamente.
%
% La concentracion final de cada tramo constituye
% la condicion inicial del siguiente, garantizando
% la continuidad de C(t).
%
% Esta solucion representa exactamente el modelo
% matematico propuesto, bajo sus hipotesis.
%
% Se utilizara como referencia para evaluar la
% precision de todos los metodos numericos.

% Limites de cada intervalo
cortes = [a t_eventos b];

% Caudales correspondientes a cada intervalo
caudales = [Q_cerrado Q_ventanas Q_cerrado Q_total];

% Funcion de referencia
C_exacta = @(t) referencia_tramos(t,C0,G,V,Cext, ...
                                  cortes,caudales);

% Vector temporal para representar la curva
% Se incluyen exactamente los instantes de discontinuidad.
t_exacta = unique([linspace(a,b,1000) t_eventos]);

% Evaluacion de la solucion analitica
y_exacta = C_exacta(t_exacta);

% Concentraciones en los tiempos experimentales
C_ref_exp = C_exacta(t_exp);

% ------------------------------------------------------------
% TABLA DE RESULTADOS
% ------------------------------------------------------------

disp(' ')
disp('============================================================')
disp(' SOLUCION ANALITICA Y DATOS EXPERIMENTALES')
disp('============================================================')

fprintf('%-15s %18s %20s\n', ...
        'Tiempo [min]','Modelo [ppm]','Experimento [ppm]')

disp('------------------------------------------------------------')

for i = 1:length(t_exp)

    fprintf('%-15.0f %18.2f %20.2f\n', ...
            t_exp(i),C_ref_exp(i),C_exp(i));

end

disp('============================================================')

% ------------------------------------------------------------
% REPRESENTACION GRAFICA
% ------------------------------------------------------------

figure(1)
clf

set(gcf,'Color','w')

% Solucion analitica
p1 = plot(t_exacta,y_exacta,'Color',[0.25 0.25 0.25], ...
          'LineWidth',2);
hold on

% Datos experimentales
p2 = plot(t_exp,C_exp,'o', ...
          'MarkerSize',7, ...
          'MarkerEdgeColor',[0.15 0.40 0.75], ...
          'MarkerFaceColor',[0.15 0.40 0.75]);

% Limites verticales de la grafica
yl = ylim;

% Instantes de discontinuidad
for i = 1:length(t_eventos)

    p3 = plot([t_eventos(i) t_eventos(i)],yl,'--', ...
              'Color',[0.65 0.65 0.65], ...
              'LineWidth',1.2);

end

ylim(yl)
xlim([a b])

% Tiempos representativos en el eje horizontal
set(gca,'XTick',cortes)

% Configuracion de la grafica
grid on
box on

xlabel('Tiempo [min]')
ylabel('Concentracion de CO2 [ppm]')

title({title('Comparacion del modelo analitico con los datos experimentales')})

legend([p1 p2 p3], ...
       'Solucion analitica', ...
       'Datos experimentales', ...
       'Discontinuidades', ...
       'Location','southoutside', ...
       'Orientation','horizontal')

set(gca,'FontSize',11,'LineWidth',1)

hold off



%% ============================================================
%% 7. RESOLUCION MEDIANTE LOS METODOS CONVENCIONALES
%% ============================================================

% Se resuelve el modelo discontinuo mediante:
%
% - Euler
% - Heun
% - Runge-Kutta de cuarto orden (RK4)
% - Runge-Kutta adaptativo (ode45)
%
% Euler, Heun y RK4 utilizan un tamaño de paso fijo,
% mientras que ode45 adapta el paso mediante el
% control del error local.
%
% Todos los metodos resuelven el intervalo completo,
% sin separar manualmente las discontinuidades.
%
% Los resultados se utilizaran posteriormente para
% realizar una comparacion general con DISODE45 y
% la solucion analitica de referencia.

% ------------------------------------------------------------
% PARAMETROS DE INTEGRACION
% ------------------------------------------------------------

% Tamaño de paso para Euler, Heun y RK4
h = 3;                       % [min]

% Numero de pasos
n = round((b-a)/h);

% Tamaño de paso efectivo
h = (b-a)/n;

% Tolerancias de integracion adaptativa
RelTol = 1e-6;
AbsTol = 1e-8;

% ------------------------------------------------------------
% RESOLUCION NUMERICA
% ------------------------------------------------------------

% Metodo de Euler
[tE,yE] = Euler(f,a,b,C0,n);

% Metodo de Heun
[tH,yH] = Heun(f,a,b,C0,n);

% Metodo RK4 convencional
[tRK4,yRK4] = RK4(f,a,b,C0,n);

% Metodo ode45 adaptativo convencional
[t45,y45,info45] = ODE45_convencional(f,a,b,C0,RelTol,AbsTol);

% ------------------------------------------------------------
% CARACTERISTICAS DE LOS METODOS DE PASO FIJO
% ------------------------------------------------------------

disp(' ')
disp('======================================================================')
disp(' CARACTERISTICAS DE LOS METODOS DE PASO FIJO')
disp('======================================================================')

fprintf('%-32s %10s %10s %10s\n', ...
        'Parametro','Euler','Heun','RK4')

disp('----------------------------------------------------------------------')

fprintf('%-32s %10d %10d %10d\n', ...
        'Orden teorico',1,2,4)

fprintf('%-32s %10.2f %10.2f %10.2f\n', ...
        'Tamaño de paso [min]',h,h,h)

fprintf('%-32s %10d %10d %10d\n', ...
        'Numero de pasos',n,n,n)

fprintf('%-32s %10d %10d %10d\n', ...
        'Evaluaciones EDO por paso',1,2,4)

fprintf('%-32s %10s %10s %10s\n', ...
        'Adaptacion del paso','No','No','No')

fprintf('%-32s %10s %10s %10s\n', ...
        'Deteccion de discontinuidades','No','No','No')

disp('======================================================================')

disp('El orden teorico corresponde a problemas suficientemente suaves.')
disp('Los tres metodos utilizan el mismo tamaño de paso.')


%% ------------------------------------------------------------
%% 7.2 INFLUENCIA DEL TAMAÑO DE PASO FIJO EN LA PRECISION
%% ------------------------------------------------------------

% Se analiza la influencia del tamaño de paso sobre
% la precision de Euler, Heun y RK4.
%
% En presencia de discontinuidades, una reduccion
% del tamaño de paso no garantiza necesariamente
% una disminucion monotona del error.
%
% Se calcula el error absoluto maximo respecto de
% la solucion analitica por tramos.

% Tamaños de paso [min]

h_vec = [0.5 1 2 3 5 6 9];

m = length(h_vec);

% Inicializacion

errorMaxE   = zeros(1,m);
errorMaxH   = zeros(1,m);
errorMaxRK4 = zeros(1,m);

h_efectivo = zeros(1,m);

% ------------------------------------------------------------
% RESOLUCION PARA CADA TAMAÑO DE PASO
% ------------------------------------------------------------

for i = 1:m

    % Numero de pasos

    n_i = round((b-a)/h_vec(i));

    % Tamaño de paso efectivo

    h_efectivo(i) = (b-a)/n_i;

    % Resolucion mediante los tres metodos

    [tEi,yEi] = Euler(f,a,b,C0,n_i);
    [tHi,yHi] = Heun(f,a,b,C0,n_i);
    [tRi,yRi] = RK4(f,a,b,C0,n_i);

    % Soluciones analiticas de referencia

    exEi = C_exacta(tEi);
    exHi = C_exacta(tHi);
    exRi = C_exacta(tRi);

    % Errores absolutos

    eEi = abs(yEi(:)-exEi(:));
    eHi = abs(yHi(:)-exHi(:));
    eRi = abs(yRi(:)-exRi(:));

    % Errores absolutos maximos

    errorMaxE(i)   = max(eEi);
    errorMaxH(i)   = max(eHi);
    errorMaxRK4(i) = max(eRi);

end

% ------------------------------------------------------------
% CONFIGURACION GENERAL DE COLORES
% ------------------------------------------------------------

color_E   = [0.85 0.33 0.10];
color_H   = [0.49 0.18 0.56];
color_RK4 = [0.00 0.45 0.74];

% ------------------------------------------------------------
% REPRESENTACION GRAFICA
% ------------------------------------------------------------

figure(2)
clf

set(gcf,'Color','w','Position',[100 100 1100 600])

% Euler

p1 = loglog(h_efectivo,errorMaxE,'o-', ...
            'Color',color_E, ...
            'LineWidth',1.5, ...
            'MarkerSize',6);

hold on

% Heun

p2 = loglog(h_efectivo,errorMaxH,'*-', ...
            'Color',color_H, ...
            'LineWidth',1.5, ...
            'MarkerSize',7);

% RK4

p3 = loglog(h_efectivo,errorMaxRK4,'+-', ...
            'Color',color_RK4, ...
            'LineWidth',1.5, ...
            'MarkerSize',7);

% Configuracion de los ejes

grid on
box on

xlabel('Tamaño de paso h [min]')
ylabel('Error absoluto maximo [ppm]')

title('Influencia del tamaño de paso fijo en la precision')

legend([p1 p2 p3],'Euler','Heun','RK4', ...
       'Location','southoutside', ...
       'Orientation','horizontal')

set(gca,'XTick',h_efectivo, ...
        'XTickLabel',{'0.5','1','2','3','5','6','9'}, ...
        'XMinorGrid','off', ...
        'YMinorGrid','off', ...
        'FontSize',11, ...
        'LineWidth',1)

xlim([min(h_efectivo)*0.8 max(h_efectivo)*1.2])

hold off





%% ============================================================
%% 8. RESOLUCION MEDIANTE DISODE45 ORIGINAL
%% ============================================================

% Se utiliza el metodo DISODE45 desarrollado por
% investigadores de la Universidad de Zaragoza.
%
% Este metodo combina Runge-Kutta adaptativo con
% mecanismos especificos de deteccion, localizacion
% y tratamiento de discontinuidades.
%
% Para identificar las discontinuidades, el metodo
% requiere una funcion de cambio (switchfun), que
% define las condiciones bajo las cuales se produce
% un cambio en el segundo miembro de la EDO.
%
% Se mantienen las mismas tolerancias utilizadas
% en ode45 para analizar las ventajas del tratamiento
% especifico de las discontinuidades.

% ------------------------------------------------------------
% CONFIGURACION DEL METODO
% ------------------------------------------------------------

opcionesDIS = disodeset('RelTol',RelTol, ...
                        'AbsTol',AbsTol, ...
                        'InitialStep',1, ...
                        'EventControl',1, ...
                        'Refine',1);

% Funcion de cambio

switchfun = @(t,C) switch_CO2(t,C,t_eventos);

% ------------------------------------------------------------
% RESOLUCION NUMERICA
% ------------------------------------------------------------

[tDIS,yDIS,tdis,ydis,idis,statsDIS] = ...
    disode45(f,switchfun,[a b],C0,opcionesDIS);

% Verificacion del tiempo final

if abs(tDIS(end)-b) > 1e-8

    error('DISODE45 no alcanzo el tiempo final.')

end


%% ------------------------------------------------------------
%% 8.1 CARACTERISTICAS DE LOS METODOS ADAPTATIVOS
%% ------------------------------------------------------------

disp(' ')
disp('======================================================================')
disp(' CARACTERISTICAS DE LOS METODOS ADAPTATIVOS')
disp('======================================================================')

fprintf('%-42s %12s %12s\n', ...
        'Parametro','ode45','DISODE45')

disp('----------------------------------------------------------------------')

fprintf('%-42s %12s %12s\n', ...
        'Tipo de paso','Variable','Variable')

fprintf('%-42s %12.1e %12.1e\n', ...
        'Tolerancia relativa',RelTol,RelTol)

fprintf('%-42s %12.1e %12.1e\n', ...
        'Tolerancia absoluta [ppm]',AbsTol,AbsTol)

fprintf('%-42s %12s %12s\n', ...
        'Control del error local','Si','Si')

fprintf('%-42s %12s %12s\n', ...
        'Adaptacion del paso','Si','Si')

fprintf('%-42s %12s %12s\n', ...
        'Funcion de cambio (switch)','No','Si')

fprintf('%-42s %12s %12s\n', ...
        'Localizacion especifica de saltos','No','Si')

fprintf('%-42s %12s %12s\n', ...
        'Tratamiento especifico de saltos','No','Si')

disp('======================================================================')


%% ------------------------------------------------------------
%% 8.2 LOCALIZACION DE LAS DISCONTINUIDADES
%% ------------------------------------------------------------

% Se comparan los instantes de discontinuidad del
% modelo con los localizados numericamente mediante
% DISODE45.

disp(' ')
disp('======================================================================')
disp(' LOCALIZACION DE DISCONTINUIDADES MEDIANTE DISODE45')
disp('======================================================================')

fprintf('Discontinuidades del modelo:   %d\n',numel(t_eventos))
fprintf('Discontinuidades detectadas:   %d\n',numel(tdis))

disp('----------------------------------------------------------------------')

if numel(tdis) == numel(t_eventos)

    % Ordenamiento de los tiempos

    eventos_ref = sort(t_eventos(:));
    eventos_det = sort(tdis(:));

    % Error absoluto de localizacion

    error_localizacion = abs(eventos_det-eventos_ref);

    fprintf('%18s %22s %22s\n', ...
            'Modelo [min]','DISODE45 [min]', ...
            'Error loc. [min]')

    disp('----------------------------------------------------------------------')

    for j = 1:length(eventos_ref)

        fprintf('%18.2f %22.10f %22.4e\n', ...
                eventos_ref(j),eventos_det(j), ...
                error_localizacion(j));

    end

else

    warning('La cantidad de discontinuidades detectadas no coincide.')

    fprintf('Instantes localizados [min]:\n')
    fprintf('%.10f ',tdis)
    fprintf('\n')

end

disp('======================================================================')


%% ------------------------------------------------------------
%% 8.3 INFLUENCIA DE LAS TOLERANCIAS
%% ------------------------------------------------------------

% Se analiza como influyen las tolerancias de
% integracion sobre la precision de los metodos
% adaptativos.
%
% Se estudia tambien la capacidad de DISODE45
% para localizar las discontinuidades al modificar
% las tolerancias.
%
% Para cada ensayo se utilizan los mismos valores
% de RelTol y AbsTol en ambos metodos.
%
% La solucion analitica por tramos se utiliza
% como referencia.

% Tolerancias relativas

tol_vec = [1e-3 1e-4 1e-5 1e-6 1e-7];

m_tol = length(tol_vec);

% Inicializacion

errMax45  = zeros(1,m_tol);
errMaxDIS = zeros(1,m_tol);

eventosDIS  = zeros(1,m_tol);
errorLocDIS = NaN(1,m_tol);

% ------------------------------------------------------------
% RESOLUCION PARA CADA TOLERANCIA
% ------------------------------------------------------------

for i = 1:m_tol

    % Tolerancias del ensayo

    rt = tol_vec(i);
    at = rt*0.01;

    % ode45 convencional

    [ti45,yi45,inf45] = ...
        ODE45_convencional(f,a,b,C0,rt,at);

    % Configuracion de DISODE45

    opcionesTolDIS = disodeset('RelTol',rt, ...
                               'AbsTol',at, ...
                               'InitialStep',1, ...
                               'EventControl',1, ...
                               'Refine',1);

    % DISODE45 original

    [tiDIS,yiDIS,tdisTol,ydisTol,idisTol,statsTolDIS] = ...
        disode45(f,switchfun,[a b],C0,opcionesTolDIS);

    % Verificacion del tiempo final

    if any(abs([ti45(end) tiDIS(end)]-b) > 1e-8)

        error('Un metodo no alcanzo el tiempo final.')

    end

    % Soluciones analiticas de referencia

    ex45  = C_exacta(ti45);
    exDIS = C_exacta(tiDIS);

    % Errores absolutos

    e45  = abs(yi45(:)-ex45(:));
    eDIS = abs(yiDIS(:)-exDIS(:));

    % Errores absolutos maximos

    errMax45(i)  = max(e45);
    errMaxDIS(i) = max(eDIS);

    % Cantidad de discontinuidades localizadas

    eventosDIS(i) = numel(tdisTol);

    % Error maximo de localizacion

    if numel(tdisTol) == numel(t_eventos)

        errorLocDIS(i) = max(abs(sort(tdisTol(:)) - ...
                                 sort(t_eventos(:))));

    else

        warning('Cantidad incorrecta de discontinuidades.')

    end

end

% ------------------------------------------------------------
% TABLA COMPARATIVA
% ------------------------------------------------------------

disp(' ')
disp('=====================================================================================')
disp(' INFLUENCIA DE LAS TOLERANCIAS EN LA PRECISION Y LOCALIZACION')
disp('=====================================================================================')

disp('Errores maximos de concentracion expresados en ppm.')
disp('AbsTol = 0.01*RelTol')
disp(' ')

fprintf('%10s %16s %18s %16s %20s\n', ...
        'RelTol','Error ode45','Error DISODE45', ...
        'Saltos detect.','Error loc. [min]')

disp('------------------------------------------------------------------------------------------')

for i = 1:m_tol

    fprintf('%10.0e %16.4e %18.4e %16d %20.4e\n', ...
            tol_vec(i),errMax45(i),errMaxDIS(i), ...
            eventosDIS(i),errorLocDIS(i));

end

disp('=====================================================================================')


%% ------------------------------------------------------------
%% 8.4 INFLUENCIA DE LA TOLERANCIA EN LA PRECISION
%% ------------------------------------------------------------

% Se representa el error absoluto maximo obtenido
% mediante ode45 y DISODE45 para diferentes tolerancias.
%
% La escala logaritmica permite comparar errores
% de distintos ordenes de magnitud.
%
% Se busca analizar si las ventajas de DISODE45
% se mantienen al variar las tolerancias de integracion.

% Configuracion de colores

color_45  = [0.80 0.15 0.20];
color_DIS = [0.00 0.60 0.40];

% Copias de los errores para la grafica

errGraf45  = errMax45;
errGrafDIS = errMaxDIS;

errGraf45(errGraf45 == 0)   = NaN;
errGrafDIS(errGrafDIS == 0) = NaN;

% ------------------------------------------------------------
% REPRESENTACION GRAFICA
% ------------------------------------------------------------

figure(3)
clf

set(gcf,'Color','w','Position',[100 100 1100 600])

% ode45

p1 = loglog(tol_vec,errGraf45,'o-', ...
            'Color',color_45, ...
            'LineWidth',1.5, ...
            'MarkerSize',6);

hold on

% DISODE45

p2 = loglog(tol_vec,errGrafDIS,'d-', ...
            'Color',color_DIS, ...
            'LineWidth',2, ...
            'MarkerSize',6);

grid on
box on

xlabel('Tolerancia relativa')
ylabel('Error absoluto maximo [ppm]')

title('Influencia de la tolerancia en la precision numerica')

legend([p1 p2],'ode45','DISODE45', ...
       'Location','southoutside', ...
       'Orientation','horizontal')

set(gca,'XTick',sort(tol_vec))

set(gca,'XMinorGrid','off', ...
        'YMinorGrid','off', ...
        'FontSize',11, ...
        'LineWidth',1)

xlim([min(tol_vec) max(tol_vec)])

hold off


%% ============================================================
%% 9. COMPARACION GENERAL DE LOS METODOS NUMERICOS
%% ============================================================

% Se comparan los cinco metodos aplicados al mismo
% modelo diferencial con discontinuidades.
%
% Se consideran dos referencias:
%
% - Concentracion experimental final: permite evaluar
%   la diferencia respecto del experimento.
%
% - Solucion analitica por tramos: permite evaluar
%   la precision numerica de cada metodo.

% ------------------------------------------------------------
% CALCULO DE LOS ERRORES ABSOLUTOS
% ------------------------------------------------------------

% Solucion analitica en los tiempos de cada metodo

C_refE   = C_exacta(tE);
C_refH   = C_exacta(tH);
C_refRK4 = C_exacta(tRK4);
C_ref45  = C_exacta(t45);
C_refDIS = C_exacta(tDIS);

% Errores absolutos respecto de la solucion analitica

EaE   = abs(yE(:)-C_refE(:));
EaH   = abs(yH(:)-C_refH(:));
EaRK4 = abs(yRK4(:)-C_refRK4(:));
Ea45  = abs(y45(:)-C_ref45(:));
EaDIS = abs(yDIS(:)-C_refDIS(:));

% Metodos evaluados

metodos = {'Euler','Heun','RK4','ode45','DISODE45'};

% Concentraciones finales de referencia

C_final_exp = C_exp(end);
C_final_ref = C_exacta(b);

% Concentraciones finales de cada metodo

C_finales = [yE(end) yH(end) yRK4(end) ...
             y45(end) yDIS(end)];

% Diferencias absolutas respecto del experimento

erroresExp = abs(C_finales-C_final_exp);

% Errores absolutos finales respecto de la solucion analitica

erroresFinales = [EaE(end) EaH(end) EaRK4(end) ...
                  Ea45(end) EaDIS(end)];

% Errores absolutos maximos en los puntos calculados
% Se utilizaran posteriormente en el analisis de precision
% y costo computacional.

erroresMaximos = [max(EaE) max(EaH) max(EaRK4) ...
                 max(Ea45) max(EaDIS)];

% ------------------------------------------------------------
% TABLA COMPARATIVA
% ------------------------------------------------------------

disp(' ')
disp('======================================================================')
disp(' COMPARACION DE LAS CONCENTRACIONES FINALES')
disp('======================================================================')

fprintf('Tiempo final:                  %.0f min\n',b)
fprintf('Concentracion experimental:    %.2f ppm (aproximada)\n',C_final_exp)
fprintf('Concentracion analitica:        %.4f ppm\n',C_final_ref)

disp('----------------------------------------------------------------------')

fprintf('%-12s %16s %17s %18s\n', ...
        'Metodo','C final [ppm]', ...
        'Dif. exp. [ppm]','Error abs. [ppm]')

disp('----------------------------------------------------------------------')

for i = 1:length(metodos)

    fprintf('%-12s %16.4f %17.4f %18.4e\n', ...
            metodos{i},C_finales(i), ...
            erroresExp(i),erroresFinales(i));

end

disp('======================================================================')


%% ------------------------------------------------------------
%% 9.1 COMPARACION DE LAS SOLUCIONES NUMERICAS
%% ------------------------------------------------------------

% Se compara la evolucion de la concentracion de CO2
% obtenida mediante los cinco metodos numericos.
%
% Se indican los instantes de discontinuidad para
% identificar los cambios en las condiciones de
% ventilacion.

% ------------------------------------------------------------
% CONFIGURACION GENERAL DE COLORES
% ------------------------------------------------------------

color_ref   = [0.25 0.25 0.25];
color_E     = [0.85 0.33 0.10];
color_H     = [0.49 0.18 0.56];
color_RK4   = [0.00 0.45 0.74];
color_45    = [0.80 0.15 0.20];
color_DIS   = [0.00 0.60 0.40];
color_event = [0.65 0.65 0.65];

% ------------------------------------------------------------
% REPRESENTACION GRAFICA
% ------------------------------------------------------------

figure(4)
clf

set(gcf,'Color','w','Position',[100 100 1100 600])

% Solucion analitica

p1 = plot(t_exacta,y_exacta,'-', ...
          'Color',color_ref,'LineWidth',2.5);
hold on

% Euler

p2 = plot(tE,yE,'o-', ...
          'Color',color_E, ...
          'LineWidth',1.2,'MarkerSize',4);

% Heun

p3 = plot(tH,yH,'*-', ...
          'Color',color_H, ...
          'LineWidth',1.2,'MarkerSize',5);

% RK4

p4 = plot(tRK4,yRK4,'+-', ...
          'Color',color_RK4, ...
          'LineWidth',1.2,'MarkerSize',5);

% ode45

p5 = plot(t45,y45,'-', ...
          'Color',color_45,'LineWidth',1.5);

% DISODE45

p6 = plot(tDIS,yDIS,'-', ...
          'Color',color_DIS,'LineWidth',2);

% Instantes de discontinuidad

yl = ylim;

for j = 1:length(t_eventos)

    p7 = plot([t_eventos(j) t_eventos(j)],yl,'--', ...
              'Color',color_event,'LineWidth',1.2);

end

ylim(yl)
xlim([a b])

set(gca,'XTick',cortes)

grid on
box on

xlabel('Tiempo [min]')
ylabel('Concentracion de CO2 [ppm]')

title('Comparacion de las soluciones numericas ante discontinuidades')

legend([p1 p2 p3 p4 p5 p6 p7], ...
       'Solucion analitica','Euler','Heun','RK4', ...
       'ode45','DISODE45','Discontinuidades', ...
       'Location','southoutside', ...
       'Orientation','horizontal')

set(gca,'FontSize',11,'LineWidth',1)

hold off


%% ------------------------------------------------------------
%% 9.2 COMPARACION DEL ERROR ABSOLUTO
%% ------------------------------------------------------------

% Se compara el error absoluto de los cinco metodos
% respecto de la solucion analitica de referencia.
%
% La escala logaritmica permite visualizar errores
% de diferentes ordenes de magnitud y analizar su
% comportamiento frente a las discontinuidades.
%
% Los errores iguales a cero no se representan,
% debido a que log(0) no esta definido.

% Copias de los errores para la representacion grafica

EgE   = EaE;
EgH   = EaH;
EgRK4 = EaRK4;
Eg45  = Ea45;
EgDIS = EaDIS;

EgE(EgE == 0)     = NaN;
EgH(EgH == 0)     = NaN;
EgRK4(EgRK4 == 0) = NaN;
Eg45(Eg45 == 0)   = NaN;
EgDIS(EgDIS == 0) = NaN;

% ------------------------------------------------------------
% REPRESENTACION GRAFICA
% ------------------------------------------------------------

figure(5)
clf

set(gcf,'Color','w','Position',[100 100 1100 600])

% Euler

p1 = semilogy(tE,EgE,'o-', ...
              'Color',color_E, ...
              'LineWidth',1.2,'MarkerSize',4);
hold on

% Heun

p2 = semilogy(tH,EgH,'*-', ...
              'Color',color_H, ...
              'LineWidth',1.2,'MarkerSize',5);

% RK4

p3 = semilogy(tRK4,EgRK4,'+-', ...
              'Color',color_RK4, ...
              'LineWidth',1.2,'MarkerSize',5);

% ode45

p4 = semilogy(t45,Eg45,'-', ...
              'Color',color_45,'LineWidth',1.5);

% DISODE45

p5 = semilogy(tDIS,EgDIS,'-', ...
              'Color',color_DIS,'LineWidth',2);

% Instantes de discontinuidad

yl = ylim;

for j = 1:length(t_eventos)

    p6 = line([t_eventos(j) t_eventos(j)],yl, ...
              'Color',color_event, ...
              'LineStyle','--','LineWidth',1.2);

end

ylim(yl)
xlim([a b])

set(gca,'XTick',cortes)

grid on
box on

set(gca,'XMinorGrid','off','YMinorGrid','off')

xlabel('Tiempo [min]')
ylabel('Error absoluto [ppm]')

title('Error absoluto de los metodos ante discontinuidades')

legend([p1 p2 p3 p4 p5 p6], ...
       'Euler','Heun','RK4','ode45','DISODE45', ...
       'Discontinuidades', ...
       'Location','southoutside', ...
       'Orientation','horizontal')

set(gca,'FontSize',11,'LineWidth',1)

hold off


%% ------------------------------------------------------------
%% 9.3 COMPORTAMIENTO CERCA DE LAS DISCONTINUIDADES
%% ------------------------------------------------------------

% Se analiza el comportamiento de los cinco metodos
% numericos en las proximidades de las discontinuidades.
%
% Se amplian las regiones correspondientes a los cambios
% de ventilacion en los minutos 13, 40 y 73.
%
% El objetivo es visualizar como cada metodo representa
% los cambios bruscos en la derivada de la concentracion.

% Amplitud de la ventana de observacion

ventana = 5;                % [min]

% ------------------------------------------------------------
% REPRESENTACION GRAFICA
% ------------------------------------------------------------

figure(6)
clf

set(gcf,'Color','w','Position',[100 50 1100 850])

for j = 1:length(t_eventos)

    subplot(3,1,j)

    % Instante de discontinuidad

    te = t_eventos(j);

    % Intervalo de observacion

    tmin = te-ventana;
    tmax = te+ventana;

    % Solucion analitica

    p1 = plot(t_exacta,y_exacta,'-', ...
              'Color',color_ref,'LineWidth',2.5);
    hold on

    % Euler

    p2 = plot(tE,yE,'o-', ...
              'Color',color_E, ...
              'LineWidth',1.2,'MarkerSize',5);

    % Heun

    p3 = plot(tH,yH,'*-', ...
              'Color',color_H, ...
              'LineWidth',1.2,'MarkerSize',6);

    % RK4

    p4 = plot(tRK4,yRK4,'+-', ...
              'Color',color_RK4, ...
              'LineWidth',1.2,'MarkerSize',6);

    % ode45

    p5 = plot(t45,y45,'-', ...
              'Color',color_45,'LineWidth',1.5);

    % DISODE45

    p6 = plot(tDIS,yDIS,'d-', ...
              'Color',color_DIS, ...
              'LineWidth',1.8,'MarkerSize',3);

    % --------------------------------------------------------
    % AJUSTE DE LOS LIMITES VERTICALES
    % --------------------------------------------------------

    % Concentraciones dentro del intervalo observado

    valores = [ ...
        y_exacta(t_exacta >= tmin & t_exacta <= tmax)(:);
        yE(tE >= tmin & tE <= tmax)(:);
        yH(tH >= tmin & tH <= tmax)(:);
        yRK4(tRK4 >= tmin & tRK4 <= tmax)(:);
        y45(t45 >= tmin & t45 <= tmax)(:);
        yDIS(tDIS >= tmin & tDIS <= tmax)(:)];

    ymin = min(valores);
    ymax = max(valores);

    margen = 0.10*(ymax-ymin);

    ylim([ymin-margen ymax+margen])
    xlim([tmin tmax])

    % Instante de discontinuidad

    yl = ylim;

    p7 = line([te te],yl, ...
              'Color',color_event, ...
              'LineStyle','--', ...
              'LineWidth',1.5);

    % Configuracion de los ejes

    set(gca,'XTick',sort(unique([tmin:2:tmax te])))

    grid on
    box on

    ylabel('CO2 [ppm]')

    title(sprintf('Discontinuidad en t = %.0f min',te))

    set(gca,'FontSize',11,'LineWidth',1)

    % Leyenda y eje horizontal en el ultimo subplot

    if j == length(t_eventos)

        xlabel('Tiempo [min]')

        legend([p1 p2 p3 p4 p5 p6 p7], ...
               'Solucion analitica', ...
               'Euler','Heun','RK4','ode45', ...
               'DISODE45','Discontinuidad', ...
               'Location','southoutside', ...
               'Orientation','horizontal')

    end

    hold off

end


%% ============================================================
%% 10. ANALISIS DEL TAMAÑO DE PASO ANTE DISCONTINUIDADES
%% ============================================================

% Se analiza la evolucion del tamaño de paso durante
% la resolucion del modelo diferencial discontinuo.
%
% Euler, Heun y RK4 utilizan un tamaño de paso fijo,
% independientemente de los cambios en la EDO.
%
% ode45 adapta el tamaño de paso mediante el control
% del error local.
%
% DISODE45 incorpora mecanismos especificos para
% detectar, localizar y tratar las discontinuidades.
%
% Se busca observar el comportamiento de los metodos
% antes, durante y despues de cada discontinuidad.

% ------------------------------------------------------------
% CALCULO DE LOS TAMAÑOS DE PASO
% ------------------------------------------------------------

% Tamaño de paso fijo de Euler, Heun y RK4

h_fijo = h*ones(size(tE(2:end)));

% Tamaños de paso de los metodos adaptativos

h_45 = diff(t45(:));
h_DIS = diff(tDIS(:));

% Tiempo inicial de cada intervalo de integracion

t_paso45 = t45(1:end-1);
t_pasoDIS = tDIS(1:end-1);

% Se consideran solamente incrementos positivos
% para su representacion en escala logaritmica.

validos45 = h_45 > 0;
validosDIS = h_DIS > 0;

% ------------------------------------------------------------
% REPRESENTACION GRAFICA
% ------------------------------------------------------------

figure(7)
clf

set(gcf,'Color','w','Position',[100 100 1100 600])

% Tamaño de paso fijo
% Euler, Heun y RK4 coinciden en la misma linea.

p1 = semilogy([a b],[h h],'--', ...
              'Color',color_ref, ...
              'LineWidth',1.5);
hold on

% ode45

p2 = semilogy(t_paso45(validos45), ...
              h_45(validos45),'o-', ...
              'Color',color_45, ...
              'LineWidth',1.3, ...
              'MarkerSize',3);

% DISODE45

p3 = semilogy(t_pasoDIS(validosDIS), ...
              h_DIS(validosDIS),'d-', ...
              'Color',color_DIS, ...
              'LineWidth',1.8, ...
              'MarkerSize',4);

% Instantes de discontinuidad

yl = ylim;

for j = 1:length(t_eventos)

    p4 = line([t_eventos(j) t_eventos(j)],yl, ...
              'Color',color_event, ...
              'LineStyle','--', ...
              'LineWidth',1.2);

end

ylim(yl)
xlim([a b])

set(gca,'XTick',cortes)

grid on
box on

set(gca,'XMinorGrid','off','YMinorGrid','off')

xlabel('Tiempo [min]')
ylabel('Tamaño de paso [min]')

title('Evolucion del tamaño de paso ante discontinuidades')

legend([p1 p2 p3 p4], ...
       'Euler, Heun y RK4', ...
       'ode45', ...
       'DISODE45', ...
       'Discontinuidades', ...
       'Location','southoutside', ...
       'Orientation','horizontal')

set(gca,'FontSize',11,'LineWidth',1)

hold off



%% ============================================================
%% 11. COMPROBACION CERCA DE LAS DISCONTINUIDADES
%% ============================================================

% Se evalua la precision de los metodos adaptativos
% en tiempos proximos a las discontinuidades.
%
% Se seleccionan dos instantes por cada discontinuidad:
% - 0.1 minutos antes del cambio.
% - 0.1 minutos despues del cambio.
%
% Cada tiempo de control se obtiene mediante una
% nueva integracion desde la condicion inicial,
% evitando interpolaciones posteriores.
%
% Se utiliza la solucion analitica como referencia.
%
% Este ensayo es complementario y sus evaluaciones
% no se incluyen en el costo computacional general.

% ------------------------------------------------------------
% TIEMPOS DE CONTROL
% ------------------------------------------------------------

delta_control = 0.1;     % [min]

t_control = sort([t_eventos-delta_control ...
                  t_eventos+delta_control]);

m_control = length(t_control);

% Inicializacion

C_control45 = zeros(1,m_control);
C_controlDIS = zeros(1,m_control);

% Opciones utilizadas por ode45

opcionesControl = odeset('RelTol',RelTol, ...
                         'AbsTol',AbsTol, ...
                         'InitialStep',1, ...
                         'MaxStep',10, ...
                         'Stats','off');

% Se mantienen las opciones originales de DISODE45.

opcionesControlDIS = opcionesDIS;

% ------------------------------------------------------------
% RESOLUCION EN LOS TIEMPOS DE CONTROL
% ------------------------------------------------------------

for i = 1:m_control

    tf = t_control(i);

    % ode45 convencional

    [tc45,yc45] = ode45(f,[a tf],C0,opcionesControl);

    % DISODE45 original

    [tcDIS,ycDIS] = disode45(f,switchfun,[a tf],C0, ...
                            opcionesControlDIS);

    % Verificacion de los tiempos finales

    if any(abs([tc45(end) tcDIS(end)]-tf) > 1e-8)

        error('Un metodo no alcanzo el tiempo de control.')

    end

    % Concentraciones obtenidas

    C_control45(i) = yc45(end);
    C_controlDIS(i) = ycDIS(end);

end

% ------------------------------------------------------------
% CALCULO DE LOS ERRORES ABSOLUTOS
% ------------------------------------------------------------

C_controlExacta = C_exacta(t_control);
C_controlExacta = C_controlExacta(:)';

errorControl45 = abs(C_control45-C_controlExacta);
errorControlDIS = abs(C_controlDIS-C_controlExacta);

% ------------------------------------------------------------
% TABLA COMPARATIVA
% ------------------------------------------------------------

disp(' ')
disp('========================================================================')
disp(' PRECISION EN LAS PROXIMIDADES DE LAS DISCONTINUIDADES')
disp('========================================================================')

disp('Referencia: solucion analitica por tramos.')
disp('Errores absolutos expresados en ppm.')
disp(' ')

fprintf('%-18s %12s %10s %13s %13s\n', ...
        'Salto [min]','Tiempo [min]','Instante', ...
        'ode45','DISODE45')

disp('------------------------------------------------------------------------')

for j = 1:length(t_eventos)

    i = 2*j-1;

    % Instante anterior a la discontinuidad

    fprintf('%-18.0f %12.1f %10s %13.4e %13.4e\n', ...
            t_eventos(j),t_control(i),'Antes', ...
            errorControl45(i),errorControlDIS(i));

    % Instante posterior a la discontinuidad

    fprintf('%-18s %12.1f %10s %13.4e %13.4e\n', ...
            '',t_control(i+1),'Despues', ...
            errorControl45(i+1),errorControlDIS(i+1));

    disp('------------------------------------------------------------------------')

end

disp('========================================================================')




%% ============================================================
%% 12. COMPARACION DE PRECISION Y COSTO COMPUTACIONAL
%% ============================================================

% Se analiza la precision obtenida por cada metodo
% en relacion con el esfuerzo computacional requerido.
%
% Se utiliza como indicador del costo computacional
% el numero de evaluaciones de la ecuacion diferencial.
%
% En DISODE45 se registran por separado las
% evaluaciones adicionales asociadas al tratamiento
% de las discontinuidades.

% ------------------------------------------------------------
% EVALUACIONES DE LA EDO
% ------------------------------------------------------------

% Metodos de paso fijo

costoE   = n;
costoH   = 2*n;
costoRK4 = 4*n;

% Metodos adaptativos

costo45  = info45.evaluaciones;
costoDIS = statsDIS(9);

% Evaluaciones adicionales de DISODE45

costoSwitchDIS = statsDIS(10);
costoGradDIS   = statsDIS(11);

% Vector de evaluaciones de la EDO

costos = [costoE costoH costoRK4 costo45 costoDIS];

% ------------------------------------------------------------
% TABLA COMPARATIVA
% ------------------------------------------------------------

disp(' ')
disp('================================================================')
disp(' COMPARACION DE PRECISION Y COSTO COMPUTACIONAL')
disp('================================================================')

fprintf('Paso fijo: %.2f min\n',h)
fprintf('RelTol:    %.1e\n',RelTol)
fprintf('AbsTol:    %.1e ppm\n',AbsTol)

disp('----------------------------------------------------------------')

fprintf('%-15s %22s %20s\n', ...
        'Metodo','Error maximo [ppm]','Evaluaciones EDO')

disp('----------------------------------------------------------------')

for i = 1:length(metodos)

    fprintf('%-15s %22.4e %20d\n', ...
            metodos{i},erroresMaximos(i),costos(i));

end

disp('================================================================')

% ------------------------------------------------------------
% TRATAMIENTO DE DISCONTINUIDADES MEDIANTE DISODE45
% ------------------------------------------------------------

disp(' ')
disp('================================================================')
disp(' EVALUACIONES ADICIONALES DE DISODE45')
disp('================================================================')

fprintf('Evaluaciones de switchfun:    %d\n',costoSwitchDIS)
fprintf('Evaluaciones de gradiente:    %d\n',costoGradDIS)
fprintf('Discontinuidades localizadas: %d de %d\n', ...
        numel(tdis),numel(t_eventos))

disp('================================================================')


%% ============================================================
%% 13. CONCLUSION GENERAL
%% ============================================================

% A partir del estudio realizado, se observa que las
% discontinuidades en una ecuacion diferencial afectan
% significativamente el comportamiento de los metodos
% numericos convencionales.
%
% En los metodos de paso fijo, la precision no depende
% exclusivamente del orden teorico ni del tamaño de paso,
% sino tambien de la posicion de las etapas de integracion
% respecto de las discontinuidades.
%
% Los ensayos realizados con Euler, Heun y RK4 muestran
% que una reduccion del tamaño de paso no garantiza
% una disminucion monotona del error.
%
% Los metodos adaptativos permiten mejorar la precision
% mediante el control del error local. Sin embargo,
% este mecanismo por si solo no garantiza un tratamiento
% adecuado de las discontinuidades.
%
% DISODE45 incorpora mecanismos especificos de deteccion,
% localizacion y tratamiento de discontinuidades mediante
% una funcion de cambio.
%
% Los resultados obtenidos muestran que DISODE45:
%
% - Localiza las tres discontinuidades del modelo.
% - Presenta el menor error absoluto maximo.
% - Mantiene un comportamiento regular al modificar
%   las tolerancias de integracion.
% - Requiere menos evaluaciones de la EDO que ode45,
%   aunque incorpora evaluaciones adicionales asociadas
%   a la funcion de cambio.
%
% Por lo tanto, para el problema analizado, DISODE45
% constituye una alternativa especialmente adecuada
% para resolver ecuaciones diferenciales discontinuas.
%
% Finalmente, debe distinguirse la precision numerica
% de la precision del modelo fisico. Una solucion
% numerica mas precisa no elimina las diferencias
% asociadas a las hipotesis del modelo matematico.

% ------------------------------------------------------------
% INDICADORES FINALES
% ------------------------------------------------------------

reduccionError = 100*(1-erroresMaximos(5)/erroresMaximos(4));

reduccionEDO = 100*(1-costoDIS/costo45);

factorPrecision = erroresMaximos(4)/erroresMaximos(5);

% ------------------------------------------------------------
% PRESENTACION DE LA CONCLUSION
% ------------------------------------------------------------

disp(' ')
disp('============================================================')
disp(' CONCLUSION GENERAL')
disp('============================================================')

fprintf('Discontinuidades localizadas:    %d de %d\n', ...
        numel(tdis),numel(t_eventos))

fprintf('Error maximo DISODE45:           %.4e ppm\n', ...
        erroresMaximos(5))

fprintf('Error final DISODE45:            %.4e ppm\n', ...
        erroresFinales(5))

fprintf('Reduccion del error maximo:      %.3f %%\n', ...
        reduccionError)

fprintf('Factor de reduccion del error:   %.2f\n', ...
        factorPrecision)

fprintf('Reduccion de evaluaciones EDO:   %.2f %%\n', ...
        reduccionEDO)

disp('------------------------------------------------------------')

disp('Las reducciones se calculan respecto de ode45,')
disp('utilizando las mismas tolerancias de integracion.')

disp(' ')

disp('DISODE45 presenta ventajas significativas en el')
disp('tratamiento de las discontinuidades del modelo')
disp('matematico estudiado.')

disp('============================================================')
disp(' FIN DE LA SIMULACION')
disp('============================================================')


