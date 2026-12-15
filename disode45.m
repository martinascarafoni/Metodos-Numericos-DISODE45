
%
%   DISODE45  is a program for the numerical integration of ODEs with
%   DISCONTINUITIES.  Filippov type systems are allowed.
%   It is based on the DOPRI5(4) pair of embedded Runge-Kutta methods.
%   The function or functions that define the manifolds of the
%   discontinuities g(x,y) are supposed to be known, provided
%   by the user.
%
% [TOUT,YOUT] = DISODE45(ODEFUN,SWITCHFUN, TSPAN,Y0) with TSPAN = [T0 TFINAL] integrates
%     the system of differential equations y' = f(t,y) from time T0 to TFINAL
%     with initial conditions Y0.
%  Input arguments:
%    ODEFUN is a function handle. For a scalar T and a vector Y, ODEFUN(T,Y)
%         must return a column vector corresponding to f(t,y).
%    SWITCHFUN is a function handle. [values, isterminal, direction]=SWITCHFUN(T,Y) must return
%         a column vector VALUES in which the component i contains the value of the
%         i function g_i(t,y) defining the i-eme discontinuity manifold.
%         It also returns a column vector ISTERMINAL and a column vector
%         DIRECTION.
%  Output arguments:
%     Each row in the solution array YOUT corresponds to a time
%     returned in the column vector TOUT.
%

function varargout=disode45(FUN,switchfun,tspan,Y,options=[])  %Function disode45
% ----------------------------------------------------------------------
%       disode45 integrates a system of discontinuous IVP
% ----------------------------------------------------------------------
%
%  TO DO!!!!!
%    Arreglar los datos de estadisticas
%    Arreglar mas opciones tipo ode45
%    Arreglar la salida tipo ode45  (estructura)
%    Calculo automatico del paso inicial tras una discontinuidad
%    Poner un control de maximo numero de pasos o de paso minimo
%
%
%  Setting the default working parameters
%
% EABS=1.e-4;
% EREL=1.e-6;
% gradswitchfun=[];
% doatswitch=@dummy;
exactgradient=0;
    % 0 means  No external function for the gradient of switchfun is provided
    % 1 means  External function for the gradient of switchfun is provided
H0=0;
eventcontrol=0;
%Refine=4;
%Verbose=0;
    % 0 means  minimum level of control of possible discontinuity
if nargin ==4
  options=struct('AbsTol',1.e-4,'RelTol',1.e-4,'Gradient',[],'GradientComponents',[], ...
  'InitialStep',[],'EventControl',0,'ActionSwitch',[],'Refine',1,'Verbose',0);
end
% if nargin>4
   if size(options.AbsTol) ~=0
       EABS=options.AbsTol;
   else
       options.AbsTol=1.e-4;
       EABS=options.AbsTol;
   end
   if size(options.RelTol) ~=0
       EREL=options.RelTol;
   else
       options.RelTol=1.e-4;
       EREL=options.RelTol;
   end
   if size(options.Gradient) ~=0
       % gradswitchfun=options.Gradient;
       exactgradient=1;
   else
       options.Gradient=@dummy;
       % gradswitchfun=options.Gradient;
   end
   if size(options.ActionSwitch) ~=0
       % doatswitch=options.ActionSwitch;
   else
       options.ActionSwitch=@dummy;
       % doatswitch=options.ActionSwitch;
   end
   if size(options.InitialStep) ~=0
       H0=options.InitialStep;
   end
   if size(options.EventControl) ~=0
       eventcontrol=options.EventControl;
   else
       options.EventControl=0;
       eventcontrol=options.EventControl;
   end
   if size(options.Refine) ~=0
       Refine=options.Refine;
   else
       options.Refine=1;
       Refine=options.Refine;
   end
   if size(options.Verbose) ~=0
       Verbose=options.Verbose;
   else
       options.Verbose=0;
       Verbose=options.Verbose;
   end
   gradcomponents=[];
   if size(options.GradientComponents) ~=0
       gradcomponents=options.GradientComponents;
   end
%end
%Persistents variables
  persistent IFIR;
%Initialization of variables
  % NMAX = 10000;
  IFIR = 1;
        %
        %  stats(1)= Naccpt
        %  stats(2)= Nrejct
        %  stats(3)= Nslideaccpt
        %  stats(4)= Nslidereject
        %  stats(5)=Nstepdis
        %  stats(6)=Number of transversal discontinuities
        %  stats(7)=Number of sliding discontinuities
        %  stats(8)=Number of exits of a sliding region
        %  stats(9)=Number of evaluations of the vector field
        %  stats(10)=Number of evaluations of the manifold function
        %  stats(11)=Number of evaluations of the  gradient function
        %
rundata=options;
if (IFIR==1)  % It is the first time the function is called
    IFIR=0;
    X=tspan(1);
    XEND=tspan(end);
    ntspan=size(tspan,2);
    neq=size(Y,1);
    nout = 1;
    if ntspan > 2   && nargout>1                      % output only at tspan points
      npoints=ntspan;
      xx = zeros(1,ntspan);
      yy = zeros(ntspan,neq);
      xx(nout) = X;
      yy(nout,:) = Y;
    else                                  % alloc in chunks
      chunk = min(max(100,50*Refine), Refine+floor((2^13)/neq));
      npoints=chunk;
      xx = zeros(1,chunk);
      yy = zeros(chunk,neq);
      xx(nout)=X;
      yy(nout,:)=Y;
      % xx=X;
      % yy=Y';
    end

    tdis=[];
    ydis=[];
    idis=[];
    stats=zeros(1,11);
    TOL= EABS + EREL* max(abs(Y));
    [g0,~, ~]=switchfun(X,Y);
    stats(10)=stats(10)+1;
    if size(gradcomponents,1)==0
        gradcomponents=ones(size(g0));
    end
    if Verbose>=1
        fprintf('\n Dimension: %i %i ', size(Y) );
        fprintf('\n Manifolds;  %i %i', size(g0))
        gra='No';
        if exactgradient
            gra='Yes';
        end
        fprintf('\n Exactgradient: %s ', gra)
        doat='Yes';
        if size(options.ActionSwitch,2)==0
            doat='No';
        end
        fprintf('\n Doatswitch: %s', doat)
        fprintf('\n Eventcontrol: %i', eventcontrol)
        fprintf('\n Refine: %i', Refine)
        fprintf('\n Tolerances: %g %g', EABS, EREL)
    end  %  End of Verbose
    aux=min( eps(1)^(2/3), max(2*(EABS+EREL),4*eps(1)));
    aux2=sqrt(eps(1));
    minfortangent=[aux, aux2];
    integration_flow=0;
    rundata.minfortangent1=minfortangent(1);
    rundata.minfortangent2=minfortangent(2);
    rundata.gradcomponents=gradcomponents;
    rundata.tspan=tspan;
    rundata.Xend=XEND;
    rundata.exactgradient=exactgradient;
    rundata.nargout=nargout;

%
%   Checking if the initial point is a discontinuity point
%
    inddis=0;
    if Verbose>=1
         fprintf('\n Startind integration X= %22.17e ', X)
    end
    [xout,yout,ff,gout,disctype,indsliding,endslid,stats]= ...
        classifypoint(X,Y,inddis,FUN,switchfun,stats,TOL,rundata);
    if disctype==3
        tdis=[tdis X];
        ydis=[ydis; Y'];
        idis=[idis -(indsliding)];
        stats(7)=stats(7)+1;
        integration_flow=2;
    elseif disctype==1
        idis=[idis indsliding];
        stats(6)=stats(6)+1;
        tdis=[tdis X];
        ydis=[ydis; Y'];
    elseif disctype==-5
        tdis=[tdis X];
        ydis=[ydis; Y'];
        idis=[idis -indsliding];
        stats(7)=stats(7)+1;
        integration_flow=4;
    elseif disctype==-6
        tdis=[tdis X];
        ydis=[ydis; Y'];
        idis=[idis -indsliding];
        stats(7)=stats(7)+1;
        integration_flow=6;
    end
%    integration_flow=4
    X=xout;
    Y=yout;
    g0=gout;
    WRK=zeros(size(Y,1),8);
    WRK(:,1)=ff;
end
if H0 ==0  %H0= was not set at the user options
   H0= min((TOL/max(1.e-15,norm(WRK(:,1))))^(1./5.),(XEND-X)/10);
end
% ----------------------------------------------------------------------
%         disctype=-1,  There is not discontinuity
%         disctype=0,  discontinuity crossed, go to normal integration
%         disctype=1,  Discontinuity detected, go to finddisc
%         disctype=3,  discontinuity found, go to sliding integration
%         disctype=5,  discontinuity detected, go to finddiscpro
%         disctype =-5,  XEND has been reached
% ----------------------------------------------------------------------

% ----------------------------------------------------------------------
%      Loop controled by variable integration_flow
%         integration_flow =0,  discontinuity crossed, go to normal integration
%         integration_flow =1,  Discontinuity detected, go to finddisc
%         integration_flow =2,  discontinuity found, go to sliding integration
%         integration_flow =3,  discontinuity detected, got to finddiscpro
%         integration_flow =4,  codimension >2, got to euler ingtegration
%         integration_flow =5,  restart integration, got to classifypoint
%         integration_flow =-1, integration ended, minimum step size
%         integration_flow =-2, integration ended, tangent surfaces
%         integration_flow =-3, integration ended, terminal discontinuity
%         integration_flow =-5,  XEND has been reached
% ----------------------------------------------------------------------
    H=H0;
  while integration_flow >=0   % main loop that distributes the flow according to the kind of point
     if integration_flow==5 || integration_flow==6
          if Verbose>=1
             if integration_flow==6
                fprintf('\n  Integration restarted, possible fail at X= %g %g, %i', X, H, disctype)
             elseif integration_flow==5
                fprintf('\n  First step or Integration restarted  %g  %g %i', X, norm(Y), disctype)
             end
          end
         %  fprintf('\n  X, Y  %g   %g   %g   %g   %g %g',X,Y)
    %         disctype
    % indsliding
    % endslid
         [xout,yout,ff,gout,disctype,indsliding,endslid,stats]=...
         classifypoint(X,Y,inddis,FUN,switchfun,stats,TOL,rundata);
         X=xout;
         Y=yout;
         g0=gout;
         WRK(:,1)=ff;
         integration_flow=0;
         if disctype==1
             disctype=0;
             integration_flow=0;
         elseif disctype==3
             integration_flow=2;
         elseif disctype==-5
             integration_flow=4;
         elseif disctype==-6
             integration_flow=6;
         elseif disctype==-7
             integration_flow=7;
         end
            % Verbose=Verbo;
            % Verbose=1;
     elseif integration_flow==0
        if Verbose >=1
            fprintf('\n Enter normalintegration nout, X, Y,  H %i %22.17e %22.17e %22.17e %22.17e', nout, X, norm(Y),H);
        end
        [WRK,xx,yy,xout,yout,Hout,integration_flow,gout,xdisaprox,nout,npoints,stats]= ...
           normalintegration(FUN,switchfun,H,X,Y,WRK,g0,xx,yy,nout,npoints,stats,rundata);
        X=xout;
        Y=yout;
        H=Hout;
        if Verbose>=1
          [gin,~,~]=switchfun(xout, yout);
          disco=any(gin.*gout <0);
          disco1=gin(gin.*gout <=0);
          fprintf('\n Exit normal integration nout, xout, yout, xdisapprox, H, disctype, disco %i %22.17e  %i % 22.17e %22.17e %22.17e %i %i %g  %g ', nout,xout, norm(yout), xdisaprox, Hout, disctype, disco, disco1)
        end  % End of Verbose
     elseif integration_flow==1 % Discontinuity detected, it must be accurately located
        tol= EABS + EREL* max(abs(Y));
        if Verbose >=1
          fprintf('\n Enter FindDisc nout, X, %i %22.17e %22.17e %22.17e',nout, X, xdisaprox, xdisaprox-X)
        end
       [xout,yout,fout,gout,Hout,integration_flow,endslid,xx,yy,tdis,ydis,idis,indsliding,nout,npoints,stats]= ...
       FindDisc(FUN,switchfun,X,Y,H,WRK,xx,yy,xdisaprox,tdis,ydis,idis,nout,npoints,stats,tol,rundata);
       if Verbose>=1
          [gin,~,~]=switchfun(X, Y);
          [ggout,~,~]=switchfun(xout, yout);
          disco=any(gin.*ggout <0);

          fprintf('\n Exit finddisc, nout, X, xout, yout, disctype, %i %g  %g %g %i %i %i', nout, X,xout, norm(yout), disctype, disco,idis(end))
          if disco==0 && disctype==1
           fprintf('\n discontinuity not crossed:  %i  %i',disctype, disco)
          end
       end  % End of Verbose
%       fprintf('\n integration_flow, disctype %i %i,',integration_flow, disctype)
       WRK(:,1)=fout;
       X=xout;
       Y=yout;
       g0=gout;
       H=Hout;
       if ntspan==2  || nargout==1
         nout=nout+1;
         xx(nout)=X;
         yy(nout,:)=Y;
         fprintf('\n nout=%i %g', nout, X)
       end
      if H==0.0
%           H=H0;  %  this could be improved
           H= 0.8*min((TOL/max(1.e-15,norm(WRK(:,1))))^(1./5.),(XEND-X)/10);
%           H=HOLD;
       end
    elseif integration_flow==2  %Filipov discontinuity; entering a sliding region
        if Verbose >=1
            fprintf('\n Enter slide X, Y, H, indsliding, %14.12g %14.12g %14.12g %i %i %i %i %i %i %i %i %i %i %i %i ', X, norm(Y),H, indsliding)
        end
        [WRKout,xout,yout,gout,Hout,integration_flow,xdisaprox,xx,yy,nout,npoints,stats]= ...
            slide(FUN,switchfun,H,X,Y,WRK,g0,xx,yy,indsliding,endslid, ...
            nout,npoints,stats,rundata);
        if Verbose>=1
           fprintf('\n Exit slide  xout, disctype, indsliding, integration_flow, %14.12g %i %i %i %i %i %i %i %i %i %i %i %i %i %i %i ', xout,disctype, indsliding, integration_flow)
        end
        X=xout;
        Y=yout;
        g0=gout;
        H=Hout;
        WRK = WRKout;
        % if integration_flow==-1
        %     fprintf('\n X= %30.28g;',X)
        %     % fprintf('\n Y=[%30.28g ; %30.28g; %30.28g;%30.28g;%30.28g];',Y)
        % end
%       fprintf('\n integration_flow, disctype %i %i,',integration_flow, disctype)
    elseif integration_flow==3  % Discontinuity inside a sliding region detected; it must be accurately located
        tol= EABS + EREL* max(abs(Y));
        if Verbose>=1
        fprintf('\n Enter finddiscpro  X, disctype, indsliding %14.12g %i %i %i %i %i %i %i %i %i %i %i %i', X, disctype, indsliding)
        end
        [WRKout,xout,yout,gout,Hout,integration_flow,xx,yy,tdis,ydis,idis,indsliding,nout,npoints,stats]= ...
            FindDiscpro(FUN,switchfun,H,X,Y,WRK,xx,yy,xdisaprox,tdis,ydis,idis,indsliding, ...
            nout,npoints,stats,tol,rundata);
        if Verbose>=1
          fprintf('\n Exit finddiscpro  xout, disctype indsliding %14.12g %i %i %i %i %i %i %i %i %i %i %i %i %i ', xout, disctype, indsliding)
        end
        WRK=WRKout;
        X=xout;
        Y=yout;
        g0=gout;
        if ntspan==2  || nargout==1
          nout=nout+1;
          fprintf('\n nout=%i %g', nout, X)
          xx(nout)=X;
          yy(nout,:)=Y;
        end
        H=Hout/4;
        if Hout==0.0
           H= 0.8*min((TOL/max(1.e-15,norm(WRK(:,1))))^(1./5.),(XEND-X)/10);
        end
    elseif integration_flow==4  || integration_flow==7 % Co-dimension >2; Euler integration
        if Verbose >=0
            if integration_flow==4
                ndis=size(indsliding,2);
                 fprintf('\n co-dimension %i Filippov point at X= %g, manifolds= %i, %i ,%i, %i, %i, %i %i %i %i %i %i %i %i ', ndis,X, indsliding);
            elseif integration_flow==7
                 fprintf('\n Tangent surfaces at X= %g, manifolds= %i, %i ,%i %i', X, indsliding);
            end
        end

       % [ffout,xx,yy,xout,yout,Hout,integration_flow,stats]=...
       %     eulerintegration(FUN,switchfun,X,Y,EABS,EREL,xx,yy,XEND,WRK,stats,Verbose);
%         if EABS > 1.e-6  ||  EREL > 1.e-6
             EABS=max(1.e-5,EABS);
             EREL=max(1.e-5,EREL);
             fprintf('\n  The integration does not control the discontinuities and can be very slow from this point')
             options=odeset('AbsTol',EABS,'RelTol',EREL);
              paso=(XEND-tspan(1))/1;
              xendnext=min(X+paso,XEND);
             %  solu=ode45(FUN, [X,min(X+paso,XEND)],Y, options);
             if ntspan>2  && nargout>1
                 tspanlast=tspan(tspan>X);
                 tspanlast=tspanlast(tspanlast <= xendnext+1.e-10);
                  tspanlast=[X, tspanlast];
                  nadd=size(tspanlast,2);
                 [xxx,yyy]=ode45(FUN, tspanlast,Y, options);
                 if nadd==2
                     xx(nout+1:nout+nadd-1)=xxx(end);
                     yy(nout+1:nout+nadd-1,:)=yyy(end,:);
                 else
                     xx(nout+1:nout+nadd-1)=xxx(2:end);
                     yy(nout+1:nout+nadd-1,:)=yyy(2:end,:);
                 end
                 nout=nout+nadd-1;
                 X=xx(nout);
                 Y=yy(nout,:)';
             else
                 tspanlast=[X,xendnext];
 %                [xxx,yyy]=ode45(FUN, tspanlast,Y, options);
                 [ffout,xxx,yyy,xout,yout,Hout,integration_flow,stats]=...
    rkintegration(FUN,switchfun,H,X,Y,EABS,EREL,xx,yy,XEND,WRK,stats,Verbose);

                 xx=[xx(1:nout) xxx(2:end)];
                 yy=[yy(1:nout,:); yyy(2:end,:)];
                 nout=size(xx,2);
                 X=xx(end);
                 Y=yy(end,:)';
             end

              if abs(X-XEND)< 1.e-14
                  integration_flow=-5;
              else
                  integration_flow=5;
              end
         % else
         %    fprintf('\n  The integration can not continue. Try larger error tolerances (larger than 1.e-6)')
         %    integration_flow=-5;
         % end

    end % end of if disctype='value'

  end %end of  WHILE disctype >= 0
  if  Verbose >=1
    if  integration_flow==-3
        fprintf('\n Integration ended at a terminal switching point \n');
    elseif integration_flow==-4
        fprintf('\n Integration ended at a co-dimension 3 switching point \n');
    elseif integration_flow==-1
        fprintf('\n Integration ended,  minimum step size reached \n');
    end
  end
  xx=xx(1:nout);
  yy=yy(1:nout,:);
  fprintf('\n nout= %i, ndis= %i %i \n \n,', nout, size(tdis))
  if nargout==1
        sol.x = xx(1:nout);
        sol.y = yy(1:nout,:)';
        sol.xd = tdis;
        sol.yd = ydis;
        sol.id = idis;
        sol.stats = stats;
        solver_output{1} = sol;
  else
        solver_output{1} = xx(1:nout).';
        solver_output{2} = yy(1:nout,:)'.';
        solver_output{3} = tdis.';
        solver_output{4} = ydis'.';
        solver_output{5} = idis.';
        solver_output{6} = stats.';  % Column vector
  end
   varargout = solver_output;
end %Fin de function INTEGRA


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Funcion normalintegration
function [WRKout,xx,yy,xout,yout,Hout,integration_flow,gxyout,xdis,nout,npoints,stats]=...
    normalintegration(FUN,switchfun,H,X,Y,WRK,gxy,xx,yy,nout,npoints,stats,rundata)
% -----------------------------------------------------------------------
% This function integrates the problem along a non sliding region
%
%       The integration follows until
%               a discontinuity point is detected; in this case it returns
%               with:
%                   A rough approximation of the discontinuity xdis
%                   A last step [x, x+h] such that  xdis-x-h < 0.15*h
%               X reaches XEND or
%               a too short stepsize is needed or a maximum number of
%                   steps is reached.
% ----------------------------------------------------------------------
%
% Input arguments
%    FUN, switchfun   function handlers for vercot field and switching surfaces
%    H
%    X, Y,  initial point to start this part of the integration
%    XEND    end point of the integration interval
%    WRK    vector containing the data of the last accepted step
%    EABS, EREL  absolute and relative error bounds
%    xx, yy   vectors containing the integration points
%    stats    vector containing the statistics of the integration
%    eventcontrol    variable to state the control to see if there is a
%         discontinuity
%
% Output arguments
%    WRKout    vector containing the data of the last accepted step
%    xx, yy    vectors containing the integration points
%    xout,  yout   integration (successful) point
%    HOLD   las succesful step size
%    XOLD, YOLD,  penultimate successful integration point
%    WRKOLD   vector containing the data of the penultimate accepted step
%    integration_flow, 1 when a  discontinuity point is detected, 0 otherwhise
%    xdis   approximate point where a discontinuity has been located
%    stats  vector containing the statistics of the integration

    eventcontrol=rundata.EventControl;
    Verbose=rundata.Verbose;
    Refine=rundata.Refine;
    XEND=rundata.Xend;
    tspan=rundata.tspan;
    EABS=rundata.AbsTol;
    EREL=rundata.RelTol;
    solyes=rundata.nargout;

    advance = true; % set to false when XEND is attained or a discontinuity is detected
  % EJECUTAR = true;
  REJECT  = false;
% UROUND=eps(1.0);
  xdis=XEND;
  xout=X;
  % WRKout=WRK;

  H=min(H,XEND-X);
  Hout=H;
  checkall=eventcontrol;
  discdetected=0;
  irestart=0;
   % gaux=gxy;
    % [gaux,~,~]=switchfun(X,Y);
  stats(10)=stats(10)+1;
   % gaux
   % gxy

    % fprintf('\n RK  X= %30.28g',X)
    % fprintf('\n Y= %30.28g  %30.28g  %30.28g  %30.28g  %30.28g',Y)
    % f0=WRK(:,1)'
    % gxy
  gxyout=gxy;
  % TOL= EABS + EREL* max(abs(Y));
  % paso=max(100*eps(X),100*eps(0.001));
  paso=100000*max(1.*eps(X),max(eps(Y))/max(0.001,norm(WRK(:,1))));
%   paso=min(1*max(100*eps(X),100*eps(0.001)),1*TOL);
   % ff=FUN(X,Y);

  if Verbose>=3
   f0=WRK(:,1);
   yaux=Y+paso*f0;
   faux=FUN(X+paso,yaux);
   stats(9)=stats(9)+1;
   gnorm=norm(faux-f0);
   [gaux,~,~]=switchfun(X+paso,yaux);
   stats(10)=stats(10)+1;
   gsign=any (gaux.*gxy<0);
   if gsign || gnorm >1
     % if Verbose >= 0
       fprintf('\n gsign, gnorm: %i %g %g %g',gsign, X, gnorm, paso)
        fprintf('\n gxy:  %28.25g %28.25g %28.25g',gxy)
        fprintf('\n gyx:  %28.25g %28.25g %28.25g',gaux)
       fprintf('\n bad crossed or too close discontinuities')
     % end
     xout=X;
     % yout=Y;
     % integration_flow=6;
     % Hout=H/10;
     % return
   end
 end
   neq=size(Y,1);
   chunk = min(max(100,50*Refine), Refine+floor((2^13)/neq));
  while (advance)
    if H < max(5*eps(X),eps(0.001))
        if Verbose >=0
         fprintf('\n Minimum step size  h=%g attained at X= %g \n  Integration stopped \n', H, X);
        end
        yout=Y;
        WRKout=WRK;
        integration_flow=-1;
        return;
    end
    [XPH,Y1,WRKout,ERR,disctype,gxyout,xdis,stagedis,stats]=RKNEW(FUN,switchfun,X,H,Y,XEND,WRK,checkall,gxy,stats,EABS,EREL);
    if Verbose>=4
       fprintf('\n primera etapa %g %g',WRKout(:,1))
       fprintf('\n segunda etapa %g %g',WRKout(:,2))
    end
    TOL= EABS + EREL* max(abs(Y1));
    if disctype==0 % No discontinuity detected
       if (ERR <= TOL)
% ----------------------------------------------------------------------
%       Accepted step
          if Verbose >=2
             fprintf('\n Paso aceptado H, X, XPH %20.15g   [%20.15g, %20.15g] ', H, X, XPH);
          end
% ----------------------------------------------------------------------
          stats(1)=stats(1)+1;  %  Accepted steps counter Naccpt
          WRK=WRKout;
          if size(tspan,2)>2 &&  solyes>1
             tnew=find(tspan>X & tspan <= XPH);
             for ii=1:size(tnew,2)
                nout=nout+1;
                xtspan=tspan(tnew(ii));
                [Y2]=ESTIRANEW(X,Y,WRK,H,xtspan);
                xx(tnew(ii))=xtspan;
                yy(tnew(ii),:)=Y2';
                fprintf('\n nout tspan=%i %g', nout, xtspan)
             end
          else
             if nout+Refine > npoints
                npoints=npoints+chunk;
                xx=[xx  zeros(1,chunk)];
                yy=[yy ; zeros(chunk,neq)];
             end
             if Refine>=2
                for irefine=1:Refine-1
                   xrefine=X+(XPH-X)*irefine/Refine;
                   [Y2]=ESTIRANEW(X,Y,WRK,H,xrefine);
                   nout=nout+1;
                   xx(nout)=xrefine;
                   yy(nout,:)=Y2;
                   fprintf('\n nout=%i %g', nout, xrefine)
                end
             end
             nout=nout+1;
             xx(nout)=XPH;
             yy(nout,:)=Y1;
             fprintf('\n nout=%i %g', nout, XPH)
          end
          Y    = Y1;
          X   = XPH;
          gxy=gxyout;
% ----------------------------------------------------------------------
%       Update the numerical approximation, the current point, the
%       first evaluation of the RK method at the next step and the
%       next stepsize to be used.
% ---------------------------------------------------------------------
           FAC = min(0.9*(TOL/(ERR+1D-17))^(1./5.), 2.0D0);
           if (REJECT)
             FAC = min(FAC, 1.0D0);
           end
           H       = FAC*H;
           REJECT  = false;
           checkall=eventcontrol;
           if discdetected==1  % discon detected at previous step
              checkall=eventcontrol+1;
              discdetected=0;
           end
      %     URO1 = 5.0D0 * max(eps(1.0), eps(X));
           if ((X-XEND) + 5.0D0 * max(eps(1.0), eps(X)) > 0.0D0)
             X = XEND;
             yout=Y;
             xout=X;
             integration_flow=-5;
             return;  % End of the integration interval reached
           end
           WRK(:,1) = FUN(XPH , Y1);
           stats(9)=stats(9)+1;
           if ((X + H - XEND) > 0.00D0)
             H = XEND - X;
           end
           irestart=0;
      else
% ----------------------------------------------------------------------
%       Rejected step
% ----------------------------------------------------------------------
         if Verbose >=2
            fprintf('\nPASO rechazado %g   [%30.20e, %g]', H, X, X+H);
         end
         FAC = max(0.9*(TOL/(ERR+1D-12))^(1./5.), 0.10D0);
         REJECT  = true;
         H       = FAC*H;
         stats(2)=stats(2)+1;  % Normal rejected steps counter Nrejct
         % EJECUTAR=false;
       end
    else  % Discontinuity detected at this step.
% ----------------------------------------------------------------------
%       Posible discontinuity
% ----------------------------------------------------------------------
        if Verbose >=3
            fprintf('\n Possible discontinuity %20.15e   [%20.15e, %20.15g] %i %i', H, X, X+H, disctype, stagedis);
  %         fprintf('\n rkne  gxy  gxyout !!!! %g %g %g %g %g %g',gxy,gxyout);
        end
        irestart=irestart+1;
        stats(5)=stats(5)+1;   % Discont. detected counter
        checkall=eventcontrol+1;
        if stagedis >7 && ERR <= TOL
               xout=X;
               yout=Y;
               Hout=H;
               integration_flow=1;
               return
        elseif stagedis >7 && ERR > TOL
            H=0.5*H;
            REJECT  = true;
        elseif irestart >= 6 || H < max(100*eps(X),eps(0.01))
            integration_flow=5;
            xout=X+paso;
            yout=Y+paso*WRK(:,1);
            return
        else
            if irestart >= 4 && X==xout && stagedis <=2  && REJECT  == true
              if Verbose >=0
               fprintf('\n  Warning!!, bad restarting?? %g  %30.20e %g  %i', H, X,ERR, stagedis);
              end
              integration_flow=6;
              xout=X;
              yout=Y;
              npasos=2;
              pause
          %%%  REVISAR   como avanzar con euler, controlando el error
              for ii=1:npasos
                xout=xout+4^ii*paso;
                yout=yout+4^ii*paso*WRK(:,1);
                WRK(:,2)=FUN(xout,yout);
                stats(9)=stats(9)+1;
                % error=paso*norm((WRK(:,2)-WRK(:,1)))/2;
              end
              return
            end
            H=min(xdis-X,H);
            REJECT  = true;
        end
% -----------------------------------------------------------------------
    end
  end
end % End of function normalintegration

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [xout,yout,fout,gout,Hout,integration_flow,endslid,xx,yy,tdis,ydis,idis,indsliding,nout,npoints,stats]= ...
    FindDisc(FUN,switchfun,X,Y,H,WRK,xx,yy,xdisaprox,tdis,ydis,idis,...
    nout,npoints,stats,tol,rundata)
% -----------------------------------------------------------------------
% The discontinuity has been detected in [ X, X+H*C(K) ]
% the discotinuity point is located using RKNEW and the function estiranew
% -----------------------------------------------------------------------
%  (xplus, yplus) is a point just after the discontinuity point
%  (xminus,yminus) is a point just before the discontinuity point
%  they are used to evaluate the Filipov vector field in case it is needed
%
%
% Input arguments
%    FUN, switchfun   function handlers for vector field and switching surfaces
%    H
%    X, Y,  initial point to start this part of the integration
%    WRK    vector containing the data of the last  step
%    EABS, EREL  absolute and relative error bounds
%    stats    vector containing the statistics of the integration
%    eventcontrol    variable to state the control to see if there is a
%         discontinuity
%    gradswitchfun  Function handler, computes the gradient of switchfun
%    doatswitch    Function handler, to be called at switching points for
%         which isterminal=-1 has been set
%
% Output arguments
%    WRKout    vector containing the data of the last accepted step
%    xout,  yout   integration (successful) point
%    disctype   type of discontinuity point
%    tdis, ydis    point where a discontinuity has been located
%    idis   hypersurface where the discontinuity is located
%    stats  vector containing the statistics of the integration
%
    %minfortangent=[rundata.minfortangent1,rundata.minfortangent2];
    Verbose=rundata.Verbose;
    %gradcomponents=rundata.gradcomponents;
    xend=rundata.Xend;
    tspan=rundata.tspan;
    Refine=rundata.Refine;
    % exactgradient=rundata.exactgradient;
    doatswitch=rundata.ActionSwitch;
    solyes=rundata.nargout;
    % gradswitchfun=rundata.Gradient;
    neq=size(Y,1);

    indsliding=-1;
    endslid=1;
    Hout=max(H,1.e-9);



%     WRKout=WRK;
    fout=WRK(:,1);
%
%   Lower extreme of the interval
%
    if xdisaprox > X+H
        X0=X+H;
       X1=min(xdisaprox,xend);
    else
        X0=X+0.9*H;
        X1=min(xdisaprox,xend);
    end
    [ynew0]=ESTIRANEW(X,Y,WRK,H,X0);
    % fprintf('\n y0 %30.28g',ynew0(1))
    [gg0,~,~]=switchfun(X0, ynew0);
    stats(10)=stats(10)+1;
    value0=min(abs(gg0(gg0~=0)));
    valuea=value0;
    if any(abs(gg0)==0)
       xout=X+min(1.e-10, max([tol/100, eps(X), 100*eps(1)]));
       yout=Y+min(1.e-10, max([tol/100, eps(X), 100*eps(1)]))*WRK(:,1);
       fout=FUN(xout,yout);
       stats(9)=stats(9)+1;
       integration_flow=0;
       [gout,~,~]=switchfun(xout, yout);
     %  H=H/2;
       endslid=1;
       % revisar  ?si isterminal=1 o -1?
       if Verbose >=1
        fprintf('\n Possible repeated discon !!!! %g %g  ',X, X0);
       end
       return
    end
%
%   Upper extreme of the interval
%
    [ynew]=ESTIRANEW(X,Y,WRK,H,X1);
    % fprintf('\n y1 %30.28g',ynew(1))
    xnew=X1;
    [gg1,isterminal,direction]=switchfun(X1, ynew);
    stats(10)=stats(10)+1;
    gcondp=(gg1.*gg0<=0).*(gg1.*direction>=0);
    if any(gcondp)  % Checking if there is a discontinuity in the interval
         value1=-max(abs(gg1(gcondp==1)));
         % valueb=value1;
         ind=find(gcondp==1);
         if Verbose >=1
             fprintf('\n discon index: %i %i %i ',ind);
         end
    else
        if min(abs(gg1))<10*eps(1)  && abs(X1-xend)<=10*eps(1) % X1 is a switching point and coincides with XEND
              inddis=find(abs(gg1)<10*eps(1));
              idis=[idis inddis];
              stats(6)=stats(6)+1;
              if Verbose >=2
                fprintf('\n Discontinuity  at X1: %g %g',X1,ynew(1))
              end
              integration_flow=-5;
              xout=xend;
              yout=ynew;
              endslid=1;
              gout=gg1;
              return
        elseif min(abs(gg1))<10*eps(1)
              inddis=find(abs(gg1)<10*eps(1));
              idis=[idis inddis];
              stats(6)=stats(6)+1;
              if Verbose >=2
                fprintf('\n Discontinuity  at X1: %g %g',X1,ynew(1))
              end
              integration_flow=5;
              xout=X1;
              yout=ynew;
              gout=gg1;
              endslid=1;
              return
        else
           if Verbose >=0
             fprintf('\n Warning failed discon !!!! %32.28g %32.28g %32.28g %32.28g  ',X,gg0);
             fprintf('\n Warning failed discon !!!! %32.28g %32.28g %32.28g %32.28g ',H,gg1);
           end
         xout=X1;
         yout=ynew;
         gout=gg1;
         integration_flow=0;
         Hout=H/2;
         endslid=1.0;
         fout=FUN(X1,ynew);
         stats(9)=stats(9)+1;
         return
        end
    end

    if abs(X1-X0)/2 < 1*max(eps(X0),eps(1))  %  22-01-2025
       xnew=X0;   %   17 - 08 - 2022
       if Verbose >=0
          fprintf('\n Warning very small step size in finddisc !!!! %g %g %g %g %g %g %g', ...
                 X, X0,X1, H,X1-X0);
       end
    elseif abs(valuea)< 1*eps(1)
       xnew=X0;   %   17 - 08 - 2022
       if Verbose >=1
          fprintf('\n Discontinuity at X0 !!!! %g %g %g %g %g %g %g', ...
                 X, X0,X1, norm(Y), norm(ynew),X1-X0);
       end
    end
%
%   Secant-Bisection Method's loop
%
    xx1=X0;  % Lower limit of the interval containing the discontinuity
    xx2=X1;  % Upper limit of the interval containing the discontinuity
    % value=value1;
    ii=1;
    while  abs(xx2-xx1)/2 >= 1*max(eps(xx1),eps(1)) && valuea >= 1*eps(1)  && ii< 60
       if Verbose >=2 && ii==1
          fprintf('\n Refining discontinuity with secant method');
       end
       xnew=X1-value1*(X1-X0)/(value1-value0);
       if xnew >= xx2 || xnew<= xx1 || abs(value1-value0)<1.e-14 || ii >20
           xnew=(xx1+xx2)/2;  % If secant method leads out the interval, use bisection
       end
       [ynew]=ESTIRANEW(X,Y,WRK,H,xnew);
       [gnew,isterminal,direction]=switchfun(xnew, ynew);
       stats(10)=stats(10)+1;
       gcondp=(gnew.*gg0<=0).*(gnew.*direction>=0);

       if any(gcondp)
          value=-max(abs(gnew(gcondp==1))); % current point is strictly after the discontinuity
          ind=find(gcondp==1);
          % valueb=value;
          xx2=xnew;
        else
          value=min(abs(gnew(ind))); % current point is before or at the discontinuity
          valuea=value;
          xx1=xnew;
          % yy1=ynew;
       end
%
%  Updating the interval where the discontinuity is located
%
       % if value <=0
       %    xx2=xnew;
       % else
       %    xx1=xnew;
       %    yy1=ynew;
       % end
%
%  Updating the two last points for the secant method
%
       X0=X1;
       value0=value1;
       X1=xnew;
       value1=value;
       ii=ii+1;
%
%  If convergence is attained, the loop is finished
%
    end %end of while
    if ii>=60
       fprintf('\n Secant method attained the maximum of iterations %g',ii);
    end
    if Verbose >=1
      fprintf('\n  discontinuity found at X=%22.17e, %g', xnew, norm(ynew) );
    end
      tdis=[tdis xnew];
      ydis=[ydis; ynew'];
      if size(tspan,2)>2  && solyes>1
          tnew=find(tspan>X & tspan <= xnew);
          for ii=1:size(tnew,2)
              nout=nout+1;
              xtspan=tspan(tnew(ii));
              [Y2]=ESTIRANEW(X,Y,WRK,H,xtspan);
              xx(tnew(ii))=xtspan;
              yy(tnew(ii),:)=Y2';
              fprintf('\n nout= %i %g',nout, xtspan)
          end
      else
          if Refine>=2
              for irefine=1:Refine-1
                   xrefine=X+(xnew-X)*irefine/Refine;
                   [Y2]=ESTIRANEW(X,Y,WRK,H,xrefine);
                   nout=nout+1;
                   xx(nout)=xrefine;
                   yy(nout,:)=Y2;
                   fprintf('\n nout= %i %g',nout, xrefine)
              end
          end
          nout=nout+1;
          if nout > npoints
               npoints=npoints+1;
               xx=[xx, 0];
               yy=[yy; zeros(1,neq)];
          end
          xx(nout)=xnew;
          yy(nout,:)=ynew';
          fprintf('\n nout=%i %g',nout, xnew)
     end

     inddis=ind(1);
%
%  Numerical discontinuity found at (xnew, ynew)
%
if any(isterminal(ind)<0) % the switching point requires calling the external function
     yout=doatswitch(xnew,ynew);
     xout=xnew;
     gout=gg0;
   %  inddis=0;
     idis=[idis inddis];
     stats(6)=stats(6)+1;
     integration_flow=5;
     if Verbose >=1
        fprintf('\n Discontinuity restarting  point at:  %g  %g %i',xnew, norm(yout), ind)
     end
     return
else
%
   if size(ind,1)~=1 || size(ind,2)~=1 && Verbose >=0
       fprintf('\n Warning, multiple dicontinuity  index= !!! %g  %g %g %g  %g %g', ind);
   end
   if any(isterminal(ind)==1 & (direction(ind).*gg0(ind)<=0)==1)  % the switching point ends the integration
       integration_flow=-2;
       idis=[idis inddis];
       stats(6)=stats(6)+1;
       if Verbose >=1
        fprintf('\n the switching point ends the integration')
       end
       xout=xnew;
       yout=ynew;
       gout=gnew;
       Hout=H;
       return
   end
   [xout,yout,fout,gout,disctype,indsliding,endslid,stats]=...
      classifypoint(xnew,ynew,inddis,FUN,switchfun,stats,tol,rundata);
end
if disctype(1)==3 && abs(endslid(1)) <=1.e-5
    idis=[idis -inddis];
    stats(7)=stats(7)+1;
    if Verbose >=1
        fprintf('\n Tangent point at:  %g  %g',xnew, ynew(1))
    end
    integration_flow=2;
elseif disctype(1)==3 && any(endslid<0)
    idis=[idis -inddis];
    stats(7)=stats(7)+1;
    if Verbose >=2
        fprintf('\n Filippov point %g %g ', xnew, ynew(1));
    end
    integration_flow=2;
 elseif disctype(1)==1
    idis=[idis inddis];
    stats(6)=stats(6)+1;
    if Verbose >=1
        fprintf('\n Transversal discontinuity, exit at: %g %g',xnew,ynew(1))
    end
    integration_flow=0;
 elseif disctype(1)==-5
    integration_flow=4;
 elseif disctype==0
    idis=[idis inddis];
    stats(6)=stats(6)+1;
    integration_flow=0;
 else
    if Verbose >=0
        fprintf('\n Other discontinuity, exit at %g %g, %g %i %i', xnew, ynew(1),endslid, disctype, inddis)
    end
    idis=[idis inddis];
    stats(6)=stats(6)+1;
    integration_flow=0;
 end
    Hout=H;
    if size(tspan,2)>2 && solyes>1
       tnew=find(tspan>xnew & tspan <= xout);
       for ii=1:size(tnew,2)
              nout=nout+1;
              xtspan=tspan(tnew(ii));
              Y2=(ynew+yout)/2;
              xx(tnew(ii))=xtspan;
              yy(tnew(ii),:)=Y2';
              print("\n nout",nout, xtspan)
       end
    end
    return
end   % End of FinDiscNew function

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Funcion RK
function [XPH,Y1,WRKout,ERR,disctype,gxyout,xdis,stagedis,stats]=...
    RKNEW(FUN,switchfun,X,H,Y,XEND,WRK,checkall,gxy,stats,EABS,EREL)                   %Funcion RK
%
%  Advance of one step by the CMR5(4) pair
%
%
%  TODO!!!!!   Afinar la aproximacion de la discontinuidad,
%   sobre todo si esta cerca del punto X, por si es una
%   discontinuidad muy cercana a la anterior.
%   Optimizar el numero de evaluaciones de switchfun(x,y)
%
%
% Input arguments
%    FUN, switchfun   function handlers for vercot field and switching surfaces
%    H
%    X, Y,  initial point to start this step
%    WRK    vector containing the data of the last accepted step
%    EABS, EREL  absolute and relative error bounds
%    checkall  how sign change of switchfun is checked
%    stats    vector containing the statistics of the integration
%
% Output arguments
%    WRKout    vector containing the data of the last accepted step
%    XPH, Y1   next integration points
%    ERR   norm of the local error estimation
%    disctype   type of discontinuity point if located (-1 otherwise)
%    xdis    approximate  point where a discontinuity has been located
%    stats  vector containing the statistics of the integration
%
  WRKout=WRK;
  A=[0,    0, 0, 0, 0, 0,0; ...
     0.108029, 0,0,0,0,0,0; ...
     0.0405108750, 0.1215326250, 0, 0, 0, 0,0; ...
     0.0607663125, 0.0, 0.1822989375, 0, 0, 0,0; ...
     0.297105016920909930065219608547,  0.0, ...
     -0.969346938437952801300701607363,  1.18312292151704287123548199882, 0, 0,0; ...
     -0.445767719936558689939662812961, 0, 2.74214758450584659845562912716, ...
     -2.34407023022786831138086780967, 0.801260365658580402864901495470, 0,0; ...
     0.166870931891601717285119862416, 0, -0.735371113362101801736678191285, ...
     1.20597299548071395090925872364, -0.136798000000000000000000000000, ...
     0.399325185989786133542299605231,0];

  C=[0.0, 0.108029, 324087.0/2000000.0, 972261.0/4000000.0, 0.510881, 0.75357, 0.9];
  B=[0.0835287062817292866236614389718, 0.0, 0.0, 0.306545998706544449984758902241, ...
      0.267965179973423262607667345489, 0.130936983245107245109927623181, ...
      0.211023131793195755673984690118];
  B1=[-0.000882201938392711047700974918454, 0, 0, 0.632177414748733110758337278349, ...
      -0.282232701759180326509200083357, 0.650937488948839926798563779927, 0];
  disctype=0;
  xdis=X+H;
  XPH=X;
  gxyout=gxy;
  gxya=gxy;
  stagedis=8;
  for K=2:7
    HH =  H*C(K);
    Y1 = Y + (H*WRK(:,1:K-1)*A(K,1:K-1)');
    if checkall>=1
       [gyx,~,direction]=switchfun(X+HH, Y1);
       stats(10)=stats(10)+1;
       auxa= sign(gyx).*sign(gxy)<=0;
       auxb=gyx.*direction>=0;
       if any(auxa.*auxb)
         disctype=1;
         xdis=X+H*C(K);
         stagedis=K;
         ERR=2.0;
         xxdis=min(gxya(auxa)./(gxya(auxa)-gyx(auxa)));
         xxdis=max(X+H*C(K-1)+H*(C(K)-C(K-1))/10,min(X+H*C(K-1)/0.92+H*(C(K)-C(K-1))*xxdis/0.92,xdis)) ;
         xdis=xxdis;
         gxyout=gyx;
         return
       end
       gxya=gyx;
    end
    WRK(:,K) = FUN(X + HH , Y1);
    stats(9)=stats(9)+1;
  end  %end of FOR
  EST= 0.0D0;
  Y1 = Y;
  for K=1:7
      EST = EST+H*WRK(:,K)'*(B(K)-B1(K));
      Y1 = Y1 + (H*WRK(:,K)'*B(K))';
  end
  ERR=max(abs(EST));
  TOL= EABS + EREL* max(abs(Y1));
   if ERR > TOL
      XPH=X+H;
      return
   end
  [ynew]=ESTIRANEW(X,Y,WRK,H,X+C(7)*H);
  [gg1,~,direction]=switchfun(X+C(7)*H, ynew);
  stats(10)=stats(10)+1;
  auxa= sign(gg1).*sign(gxy)<=0;
  auxb=gg1.*direction>=0;
  if any(auxa.*auxb)
      xdis=X+C(7)*H;
      disctype=1;
      stagedis=7;
      gxyout=gg1;
      ERR=2.0;
      return
  end
  [g1,~,direction]=switchfun(X+H, Y1);
  stats(10)=stats(10)+1;
  WRKout=WRK;
  ERR=max(abs(EST));
  stats(10)=stats(10)+1;
  auxa= sign(g1).*sign(gxy)<=0;
  auxb=g1.*direction>=0;
  if any(auxa.*auxb)
      xdis=X+H;
      disctype=1;
      stagedis=8;
      gxyout=g1;
      return
  end
  if ERR > TOL/10 || X+1.1*H>XEND
      XPH=X+H;
      gxyout=g1;
      return
  end
  xnew=min(X+1.1*H,XEND);
  [ynew]=ESTIRANEW(X,Y,WRKout,H,xnew);
  [gyx,~,direction]=switchfun(xnew, ynew);
  stats(10)=stats(10)+1;
     gnew=gyx;
     auxa= sign(gyx).*sign(gxy)<=0;
     auxb=gyx.*direction>=0;
     auxend=any(auxa.*auxb);
   if checkall==0
    if ERR > TOL || any(auxa.*auxb)  %possible disc. if error test failed
        for K=2:7
         Y2 = Y + (H*WRK(:,1:K-1)*A(K,1:K-1)');
         [gyx,~,direction]=switchfun(X+H*C(K), Y2);
         stats(10)=stats(10)+1;
         auxa= sign(gyx).*sign(gxy)<=0;
         auxb=gyx.*direction>=0;
         %% REVISAR   si gyx cambia con respecto a la etapa anterior
         if any(auxa.*auxb)
%            xdis=X+H*C(K);
            disctype=1;
            stagedis=K;
            xxdis=min(gxya(auxa)./(gxya(auxa)-gyx(auxa)));
            xxdis=min(X+H*C(K-1)/0.92+H*(C(K)-C(K-1))*xxdis/0.92,X+H*C(K)) ;
            xdis=xxdis;
            gxyout=gyx;
            return
         end
         gxya=gyx;
       end
    end
   end
   if auxend
          xdis=xnew;
          gxyout=gyx;
          disctype=1;
          stagedis=8;
         % fprintf('\n despues %g %g,', gxy)
         % fprintf('\n despues %g %g,', g1)
          return
   end
   if checkall>=2 && ERR <= TOL
      for icheck=1:6*checkall
          xcheck=X+H*icheck/(6*checkall+1)+0.1*H;
          [Y2]=ESTIRANEW(X,Y,WRKout,H,xcheck);
          [gyx,~,direction]=switchfun(xcheck, Y2);
          stats(10)=stats(10)+1;
          auxa= sign(gyx).*sign(gxy)<=0;
          auxb=gyx.*direction>=0;
          if any(auxa.*auxb)
              disctype=1;
              xdis=xcheck;
              gxyout=gyx;
              return
          end
      end
   end
   if ERR <= TOL
      gxyout=gnew;
   end
  XPH=X+H;
  WRKout=WRK; %Variable de entrada/salida

end % End of funciton RKNEW

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

  %Funcion ESTIRA
function [Y1]=ESTIRANEW(X,Y,WRK,H,XA)  %Function ESTIRA
% -----------------------------------------------------------------------
% This function uses the continuous extension  of the step
% [X, X+H] to get an approximation of order five at the
% point XA, with XA in [X,X+H+0.3*H]
% -----------------------------------------------------------------------
%
%   X,Y
%   H
%   WRK,
%   XA

%   Y1  approximation at XA
%
%
%  Coefficients of the 5th order continuous
%
     t=(XA-X)/H;
     co(1) = t*(1 ...
            +t*(-4.25482623019970324911717856546 ...
            +t*( 8.11020341573537879642017144065 ...
            +t*(- 7.14661687329236236287641040756 ...
            +t*2.37476839403841610219707897135))));
     co(2) = 0.0d0;
     co(3) = 0.0d0;
     co(4) = t^2*(7.93551021432329404292127641510 ...
            +t*( -23.2538532563247245209857499444 ...
            +t*( 24.7860177529639518319024202303 ...
            +t*(-9.16112871225597690385318779877))));
     co(5) = t^2*(-6.37926427286141426113267663301 ...
            +t*(27.8656872767412852432264442101 ...
            +t*(-36.6974115226181735878538005999 ...
            +t*15.4789536987117258683677003683)));
     co(6) = t^2*(4.08744193814364535150016196301 ...
            +t*( -19.5724043305317507841599511570 ...
            +t*(30.2452973037891945586149965449 ...
            +t*(-14.6293979281559818808452797278))));
     co(7) = t^2*(-1.38886164940582188417158317964 ...
            +t*(6.85036689437981126549908545057 ...
            +t*(-11.1872866608426104397872057677...
            +t*5.93680454766181681413368818688)));
     cont=WRK(:,1:7)*co(1:7)';
%
%  Computation of the approximation at X+t*H
%

     % co(1)= 0.08352870628172928662366143898+...
     %       0.10833226382936095050591041754*(t-1)+ ...
     %       0.94376671763641998485566302463*(t-1)^2 + ...
     %       3.27141986295009036688531952391*(t-1)^3 + ...
     %       4.72722509689971814810898444919*(t-1)^4 + ...
     %       2.37476839403841610219707897135*(t-1)^5;
     % co(2) = 0.0d0;
     % co(3) = 0.0d0;
     % co(4)= 0.30654599870654444998475890223 ...
     %    -0.55211188975166266877095507565*(t-1)...
     %    -4.721230159426937567153330024*(t-1)^2 ...
     %   -15.7210693670286862319079470108*(t-1)^3 ...
     %   -21.01962580831593268736351876355*(t-1)^4 ...
     %    -9.16112871225597690385318779876*(t-1)^5;
     % co(5)=0.26796517997342326260766734549+...
     %     1.44365568758696219783727880618*(t-1) + ...
     %    11.82286540877065862510085608089*(t-1)^2 + ...
     %    35.8655781733858495754882454935*(t-1)^3+ ...
     %    40.6973569709404557539847012416*(t-1)^4+ ...
     %    15.4789536987117258683677003683*(t-1)^5;
     % co(6)= 0.13093698324510724510992762311...
     %    -2.70812954093109281924594200438*(t-1) ...
     %   -19.45196651227625845774250951659*(t-1)^2 ...
     %   -44.8851943969347913581527622554*(t-1)^3 ...
     %   -42.9016923369907148456114020941*(t-1)^4 ...
     %   -14.6293979281559818808452797278*(t-1)^5;
     % co(7)=  0.21102313179319575567398469011+...
     %     2.70825347926643233967370785603*(t-1) ...
     %   +11.40656454529611741493932043467*(t-1)^2 ...
     %   +21.46926572762753764768714424857*(t-1)^3 ...
     %   +18.4967360774664736308812351667*(t-1)^4 ...
     %    +5.93680454766181681413368818688*(t-1)^5;
     % cont=WRK(:,1:7)*co(1:7)';

  Y1=Y+H*cont;

end % End of funciton estiranew

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Funcion graddif
function [gxd,stats]=graddif(switchfun,t,y,ind,tol,stats,v)
 if nargin==7
    N=1;
    vv=v;
 elseif nargin==6
    N=size(y,1);
    vv=eye(N);
 end
 gxd=zeros(N,1);
 for it=1:N
   v=vv(:,it);
   if tol > 1.e-5
      e=sqrt(eps(1));
      [gy,~,~]=switchfun(t,y);
      stats(10)=stats(10)+1;
      z=y+e*v;
      [gz,~,~]=switchfun(t,z);
      stats(10)=stats(10)+1;
      gxdit=(gz(ind)-gy(ind))/e;
   elseif tol > 1.e-8
      e=eps(1)^(1/3);
      [gz1,~,~]=switchfun(t,y+e*v/2);
      [gz2,~,~]=switchfun(t,y-e*v/2);
       stats(10)=stats(10)+2;
      gxdit=(gz1(ind)-gz2(ind))/e;
   elseif tol>1.e-11
      % n=max([3, floor(14+log10(tol))]);
      e=0.9*eps(1)^(1/6);
      [gz1,~,~]=switchfun(t,y+e*v);
      [gz2,~,~]=switchfun(t,y+e*v/2);
      [gz3,~,~]=switchfun(t,y-e*v/2);
      [gz4,~,~]=switchfun(t,y-e*v);
      stats(10)=stats(10)+4;
      gxdit=(-gz1(ind)+8*gz2(ind)-8*gz3(ind)+gz4(ind))/(6*e);
   else
      e=0.9*eps(1)^(1/8);
      [gz1,~,~]=switchfun(t,y+e*v);
      [gz2,~,~]=switchfun(t,y+2*e*v/3);
      [gz3,~,~]=switchfun(t,y+e*v/3);
      [gz4,~,~]=switchfun(t,y-e*v/3);
      [gz5,~,~]=switchfun(t,y-2*e*v/3);
      [gz6,~,~]=switchfun(t,y-e*v);
      stats(10)=stats(10)+6;
      gxdit=(1*gz1(ind)-9*gz2(ind)+45*gz3(ind)-45*gz4(ind)+9*gz5(ind)-1*gz6(ind))/(20*e);
   end
   gxd(it)=gxdit;
 end
end


function [gt,stats]=gradt(switchfun,t,y,ind,tol,stats)           %Funcion gradt

   if tol > 1.e-7
       e=1.e-8;
      [g1,~,~]=switchfun(t,y);
      [g2,~,~]=switchfun(t+e,y);
      stats(10)=stats(10)+2;
      gt=(g2(ind)-g1(ind))/1.e-8;
   elseif tol > 1.e-8
      e=1.e-6;
      [g1,~,~]=switchfun(t+e/2,y);
      [g2,~,~]=switchfun(t-e/2,y);
      stats(10)=stats(10)+2;
      gt=(g1(ind)-g2(ind))/e;
   elseif  tol> 1.e-11
      n=max([3, floor(15+log10(tol))]);
      e=10^(-n);
      [g1,~,~]=switchfun(t+e,y);
      [g2,~,~]=switchfun(t+e/2,y);
      [g3,~,~]=switchfun(t-e/2,y);
      [g4,~,~]=switchfun(t-e,y);
      stats(10)=stats(10)+4;
      gt=(-g1(ind)/6+4*g2(ind)/3-4*g3(ind)/3+g4(ind)/6)/e;
   else
      e=0.9*eps(1)^(1/8);
      [g1,~,~]=switchfun(t+e,y);
      [g2,~,~]=switchfun(t+2*e/3,y);
      [g3,~,~]=switchfun(t+e/3,y);
      [g4,~,~]=switchfun(t-e/3,y);
      [g5,~,~]=switchfun(t-2*e/3,y);
      [g6,~,~]=switchfun(t-e,y);
      stats(10)=stats(10)+6;
      gt=(1*g1(ind)-9*g2(ind)+45*g3(ind)-45*g4(ind)+9*g5(ind)-1*g6(ind))/(20*e);
   end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Funcion dummy
function yout=dummy(~,y)
   yout=y;
   if Verbose >=0
     fprintf('\n\n Warning !!   No function actionatswitch provided \n');
     fprintf('\n Check the options in the call to DISODESET \n\n');
   end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Function classifypoint
function [xout,yout,fout,gout,disctype,indsliding,endslid,stats]= ...
  classifypoint(x,y,inddis,FUN,switchfun,stats,tol,rundata)

    % minfortangent=[rundata.minfortangent1,rundata.minfortangent2];
    Verbose=rundata.Verbose;
    gradcomponents=rundata.gradcomponents;
    exactgradient=rundata.exactgradient;
    gradswitchfun=rundata.Gradient;

    if Verbose >=3
      fprintf('\n Enter classifypoint  %d %i %i %i',x, inddis);
    end
%
%  Detecting if the point belongs to any switching manifod
%
  [g0,~,direction]=switchfun(x,y);
  stats(10)=stats(10)+1;
  fout = FUN(x,y);
  stats(9)=stats(9)+1;
  paso=1000*max(100*eps(x),max(eps(y))/max(0.001,norm(fout)));
  xxminus=x-paso;
  yyminus=y-paso*fout;
  [gm,~,~]=switchfun(xxminus,yyminus);  % Point before x,y
  stats(10)=stats(10)+1;
  xxplus=x+paso;
  yyplus=y+paso*fout;
  [gp,~,~]=switchfun(xxplus,yyplus); % Point after x,y
  stats(10)=stats(10)+1;
%  fprintf('\n x,x-paso,x+paso %30.28g %30.28g %30.28g', x, x-paso, x+paso)
    condicion0=abs(g0) <= 500 * eps(1);
    condicion1=(gp.* gm ) <= 0;
    condicion2=gp.*direction >=0;
    condicion = (condicion0 + condicion1).*condicion2;
   ind=find(condicion>=1);
  if size(ind,1)==0
     xout=x;
     yout=y;
     gout=g0;
     disctype=0;
     endslid=0;
     if Verbose >=1
        fprintf('\n Point is not a discontinuity  %g %g %g %g',x, y(1), min(abs(g0)));
     end
     indsliding=[];
     return
  end

%
%  Finding the manifolds the point is a switching point
%  and ordeing them as they have appeared
%

  if inddis==0
     inddis=[];
  end
  ndis=size(ind,1);
  ndisin=size(inddis,2);
  inddisout=zeros(1,ndis);
  % den=zeros(ndis,ndis);
  ggt=zeros(1,ndis);
  ggxd=zeros(size(y,1),ndis);
  nono=zeros(1,ndis);
  disctype=zeros(1,ndis);
  for j= 1:ndisin
      i=find(ind==inddis(j));
      inddisout(j)=ind(i);
      ind(i)=0;
  end
%  iaux=find(ind~=0);
  inddisout(ndisin+1:ndis)=ind(ind~=0);
  if ndis>15
     xout=x;
     yout=y;
     gout=g0;
     disctype=-5;
     endslid=zeros(1,ndis);
     indsliding=inddisout;
     if Verbose >=3
       fprintf('\n 15 or more discontinuities, x, y, indsliding  %g %g %i %i %i %i \n',x, y(1),inddisout);
     end
     return
  end
%
%  Computing the vectors normal to the switching surfaces
%
  for i=1:ndis
     if exactgradient  && gradcomponents(inddisout(i))==1
        [ggt(i),stats]=gradt(switchfun,x,y,inddisout(i),min(1.e-8,tol/10),stats);
        ggxd(:,i)=feval(gradswitchfun,x,y,inddisout(i));
        stats(11)=stats(11)+ 1;
     else
        [ggt(i),stats]=gradt(switchfun,x,y,inddisout(i),min(1.e-8,tol/10),stats);
        [ggxd(:,i),stats]=graddif(switchfun,x,y,inddisout(i),min(1.e-8,tol/10),stats); % Gradient for all components
     end
     nono(i)=sqrt(ggt(i)^2+ggxd(:,i)'*ggxd(:,i));
  end
  if ndis==1
      [xout,yout,fout,gout,disctype, indsliding,endslid,outputside,stats]= ...
          onediscon(FUN,switchfun,x,y,xxminus,yyminus, xxplus, yyplus,tol, ...
          inddisout,g0,ggt,ggxd,nono,stats,rundata);
  elseif ndis==2
       [xout,yout,fout,gout,disctype, indsliding,endslid,outputsideout,stats]= ...
         twodiscon(FUN,switchfun,x,y,tol,inddisout,g0,ggt,ggxd,nono,stats,rundata);

  elseif ndis>=3
      inddispast=inddisout;
      gpast=zeros(size(inddisout));
   % fprintf('\n   entra three, ndis %i  ',  ndis)
       [xout,yout,fout,gout,disctype, indsliding,endslid,outputsideout,stats]= ...
         threediscon(FUN,switchfun,x,y,tol,gpast,inddispast,inddisout,g0,ggt,ggxd,nono,stats,rundata);
       % fprintf('\n   sale three')
  end

end   %  End of classifypoint function

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%
%   This function analizes the flow of the vector field at two
%   points at each side of the switching surface
%
function [xout,yout,fout,gout,endslid,disctype,outputside,gf1,gf2,stats]=...
   disconflow(FUN,switchfun,x,y,xminus,xplus,yminus,yplus,inddis,gt,gfx,f1,f2,tol,stats,rundata)


minfortangent=[rundata.minfortangent1,rundata.minfortangent2];
    Verbose=rundata.Verbose;
    % gradcomponents=rundata.gradcomponents;
    % exactgradient=rundata.exactgradient;
    % gradswitchfun=rundata.Gradient;

   normgrad=sqrt(gt^2+gfx'*gfx);
   if abs(gt)< 1.e-14
     normf1=max(1+eps(1),norm(f1));
     normf2=max(1+eps(1),norm(f2));
   else
     normf1=sqrt(1+norm(f1)^2);
     normf2=sqrt(1+norm(f2)^2);
   end
   gf1=(gt+gfx'*f1);
   gf2=(gt+gfx'*f2);
   gfxf1=gf1/max(eps(1),normgrad)/normf1;
   gfxf2=gf2/max(eps(1),normgrad)/normf2;
   % if (gfxf1<0 && gfxf1 >-minfortangent(2)) || (gfxf2>0 && gfxf2 <minfortangent(2))
   %    paso=max(2*eps(x),min(tol/10, 1.e-8))/max([1,abs(gt),norm(gfx)]);
   %    xminus=xminus-paso*gt;
   %    yminus=yminus-paso*gfx;
   %    xplus=xplus+paso*gt;
   %    yplus=yplus+paso*gfx;
   %    ff1=FUN(xminus,yminus);
   %    ff2=FUN(xplus,yplus);
   %    stats(9)=stats(9)+2;
   %
   % else
      ff1=f1;
      ff2=f2;
   % end
   if Verbose >=3
      gminus=switchfun(xminus,yminus);
      gplus=switchfun(xplus,yplus);
      fprintf('\n Data for classifying, x, inddis: %30.28g %i',x, inddis)
      fprintf('\n Data for classifying, g: %d %d',gminus(inddis), gplus(inddis))
      fprintf('\n Data for classifying, gt: %22.20g %22.20g %22.20g %22.20g',gt)
      fprintf('\n Data for classifying, gfxf1: %d',gfxf1)
      fprintf('\n Data for classifying, gfxf2: %d',gfxf2)
      fprintf('\n Data for classifying, bound: %d %d %d',minfortangent, tol)
   end
   if max(abs(gfxf1),abs(gfxf2)) < minfortangent(1)  % Vector field Tangent at both sides of the surface
      if Verbose>=4
         fprintf('\n Warning! the vector field is tangent at both sides of the switching surface ');
         fprintf('\n The integration can not be reliable \n');
      end
      endslid=-max([1.e-18 abs(gfxf1) abs(gfxf2)]);
      endslid=max(gfxf1,gfxf2)-minfortangent(1);
       outputside=0;
       if   norm(f2-f1) < 150*norm(yplus-yminus)+abs(xplus-xminus)
            endslid=10*eps(1);
            if gfxf2>=0
                outputside=2;
                xout=xplus;
                yout=yplus;
                gout=switchfun(xplus,yplus);
            else
                outputside=1;
                xout=xminus;
                yout=yminus;
                gout=switchfun(xminus,yminus);
            end
       end
   elseif gfxf1>-minfortangent(1) && gfxf2<minfortangent(1)  % gfxf1 and gfxf2 are opposite and at least one is not close to zero
      % if gfxf1<=0
      %     endslid=-(gfxf1+minfortangent(1));
      % elseif gfxf2>=0
      %     endslid=gfxf2-minfortangent(1);
      % else
      %  endslid=-min([abs(gfxf1) abs(gfxf2)]);
      % end
      endslid=max(-(gfxf1+minfortangent(1)),gfxf2-minfortangent(1));
      outputside=0;
   elseif gfxf2<minfortangent(1) && gfxf1<-minfortangent(2) % gfxf1 negative enough and the other negative or close to zero
      yout=yminus;
      xout=xminus;
      outputside=1;
      endslid=abs(gfxf1);
      endslid=abs(gfxf1)-minfortangent(1);
   elseif gfxf2<minfortangent(1) && gfxf1<0 % gfxf1 negative (not enough) and the other negative or close to zero
      %  gminus=switchfun(xminus,yminus);
      stats(10)=stats(10)+1;
      xout=xminus;
      yout=yminus;
      fout=f1;
      outputside=1;
      endslid=max(minfortangent(1)+2*eps(1),abs(gfxf1));
      endslid=max(2*eps(1),abs(gfxf1)-minfortangent(1));
      % [salir1,xout,yout,ff1,stats]=test_exit(FUN,switchfun,x,y,1,xminus,yminus,gminus,f1,normf1,normgrad,gfxf1,gt,gfx,tol,inddis,indsliding,stats,rundata);
      % % [salir1,xout,yout,ff1,stats]=test_exit(FUN,switchfun,x,y,xminus,yminus,gminus,f1,normf1,gfxf1,tol, inddis,indsliding,stats);
      % if salir1
      %       outputside=1;
      %       endslid=abs(gfxf1);
      % else
      %       outputside=0;
      %       endslid=-max(1.e-18,abs(gfxf1));
      % end
    elseif gfxf1 > -minfortangent(1) && gfxf2> minfortangent(2)
          yout=yplus;
          xout=xplus;
          outputside=2;
          endslid=abs(gfxf2);
          endslid=abs(gfxf2)-minfortangent(1);
    elseif gfxf1 > -minfortangent(1) && gfxf2> 0
          % gplus=switchfun(xplus,yplus);
          stats(10)=stats(10)+1;
          xout=xplus;
          yout=yplus;
          fout=f2;
          outputside=2;
          endslid=max(minfortangent(1)+2*eps(1),abs(gfxf2));
          endslid=max(2*eps(1),abs(gfxf2)-minfortangent(1));
          % [salir1,xout,yout,ff2,stats]=test_exit(FUN,switchfun,x,y,2,xplus,yplus,gplus,f2,normf2,normgrad,gfxf2,gt,gfx,tol,inddis,indsliding,stats,rundata);
          % if salir1
          %    outputside=2;
          %    endslid=abs(gfxf2);
          % else
          %    outputside=0;
          %    endslid=-max(1.e-18,abs(gfxf2));
          % end

   elseif gfxf2>0 && gfxf1<0
        fprintf('\n  WARNING !!!!!! The solution has two possible exits from sliding')
        fprintf('\n  The code chose the path most orthogonal to the switchiong manifold')
      fprintf('\n Data for classifying, gfxf1: %d',gfxf1)
      fprintf('\n Data for classifying, gfxf2: %d',gfxf2)
      fprintf('\n Data for classifying, bound: %d %d %d',minfortangent, tol)
        if abs(gfxf1*normf1) > abs(gfxf2*normf2)
            yout=yminus;
            xout=xminus;
            outputside=1;
            endslid=max(minfortangent(1)+2*eps(1),abs(gfxf1));
        else
            outputside=2;
            yout=yplus;
            xout=xplus;
            endslid=max(minfortangent(1)+2*eps(1),abs(gfxf2));
        end
   else          %  Unexpected case.
       fprintf('\n WARNING  Unexpected case in classifying the discontinuity %g  %g', gfxf1,gfxf2)
          % REVISAR
   end
   if outputside==1
       fout=ff1;
       gout=switchfun(xminus,yminus);
       % endslid=abs(gfxf1);
       disctype=1;
   elseif outputside==2
       fout=ff2;
       gout=switchfun(xplus,yplus);
       % endslid=abs(gfxf2);
       disctype=1;
   elseif outputside==0
       yout=y;
       xout=x;
       gout=(switchfun(xminus,yminus)+switchfun(xplus,yplus))/2;
       % gout=switchfun(x,y);
       gout(inddis)=0;
       disctype=3;
       % endslid=-max(1.e-18,abs(gfxf1));
       if abs(normf1*gfxf1-normf2*gfxf2)<1.e-15
            fout=(f1+f2)/2;
       elseif abs(normf1*gfxf1)<abs(normf2*gfxf2)
            aux=normf1*gfxf1/normf2/gfxf2;
            alfa=aux/(aux-1);
            fout=(1-alfa)*f1+alfa*f2;
       else
            aux=normf2*gfxf2/normf1/gfxf1;
            alfa=1/(1-aux);
            fout=(1-alfa)*f1+alfa*f2;
       end
   end
  if Verbose >=3
      fprintf('\n Discontinuity type: %i %i %i', disctype)
  end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [xout,yout,fout,gout,disctype, indsliding,endslid,outputside,stats]= ...
    onediscon(FUN,switchfun,x,y,xxminus,yyminus, xxplus, yyplus,tol, ...
    inddis,g0,ggt,ggxd,nono,stats,rundata)

    % minfortangent=[rundata.minfortangent1,rundata.minfortangent2];
    % Verbose=rundata.Verbose;
    % gradcomponents=rundata.gradcomponents;
    % exactgradient=rundata.exactgradient;
    % gradswitchfun=rundata.Gradient;

     gminus=zeros(size(g0));
     gplus=zeros(size(g0));
     if g0(inddis)< 0
        gminus=g0;
        xxminus=x;
        yyminus=y;
     elseif g0(inddis)> 0
        gplus=g0;
        xxplus=x;
        yyplus=y;
     end
%
%  Compute points at both sides the  switching surface if neccessary
%
     ii=0;
     while ((gminus(inddis)>=0) && ii < 50)   % Should be ii < 4 for example ?
          paso=2^ii*eps(1);
          yyminus=y-paso*ggxd/nono;
          xxminus=x-paso*ggt/nono;
          [gminus,~,~]=switchfun(xxminus,yyminus);
          stats(10)=stats(10)+1;
          ii=ii+1;
          paso1=-paso;
     end
     ii=0;
     while (gplus(inddis)<=0)  && ii < 50   % Should be ii < 4 for example ?
          paso=2^ii*eps(1);
          yyplus=y+paso*ggxd/nono;
          xxplus=x+paso*ggt/nono;
          [gplus,~,~]=switchfun(xxplus,yyplus);
          stats(10)=stats(10)+1;
          ii=ii+1;
          paso1=paso;
     end
      ii=0;
     paso1=paso1/2;
     paso=paso1;
     while paso1 >1.e-19 && ii<=40
         ii=ii+1;
         paso1=paso1/2;
         xm=x+paso*ggt/nono;
         ym=y+paso*ggxd/nono;
         [gg,~,~]=switchfun(xm,ym);
         stats(10)=stats(10)+1;
         if gg(inddis)<0
             xxminus=xm;
             yyminus=ym;
             paso=paso+paso1/2;
         elseif gg(inddis)>0
             xxplus=xm;
             yyplus=ym;
             paso=paso-paso1/2;
         else
             paso=paso-paso1/2;
         end
     end
       f1=FUN(xxminus,yyminus);
       f2=FUN(xxplus,yyplus);
       stats(9)=stats(9)+2;
       [xout,yout,fout,gout,endslid,disctype,outputside,~,~,~]= ...
         disconflow(FUN,switchfun,x,y,xxminus,xxplus,yyminus, ...
         yyplus,inddis,ggt,ggxd,f1,f2,tol,stats,rundata);
     indsliding=inddis;
     return
end



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [xout,yout,fout,gout,disctype, indsliding,endslid,outputsideout,stats]= ...
    twodiscon(FUN,switchfun,x,y,tol,inddis,g0,ggt,ggxd,nono,stats,rundata)

    % minfortangent=[rundata.minfortangent1,rundata.minfortangent2];
    Verbose=rundata.Verbose;
    % gradcomponents=rundata.gradcomponents;
    % exactgradient=rundata.exactgradient;
    % gradswitchfun=rundata.Gradient;

  ndis=2;
  endslid=zeros(1,2);
  paralel=ggt(1)'*ggt(2)+ggxd(:,1)'*ggxd(:,2);
  paralel=paralel/nono(1)/nono(2);
  gout=g0;
  idis1=inddis(1);
  idis2=inddis(2);
  if abs(abs(paralel)-1)<1.e-8
     xout=x;
     yout=y;
     fout=0;
     gout=g0;
     disctype=-7;
     indsliding=inddis;
     outputsideout=[0 0];
     if Verbose >=3
        fprintf('\n Tangent surfaces  %g %g %g %g',x, min(abs(g0)),indsliding);
     end
     return
  end
  den=(ggt'*ggt+ggxd'*ggxd)./nono;
  x11=0;
  x12=0;
  x21=0;
  x22=0;
  if g0(idis1)<0 && g0(idis2)<0
          x11=x;
          y11=y;
          % g11=g0;
  elseif g0(idis1)<0 && g0(idis2)>0
          x12=x;
          y12=y;
          % g12=g0;
  elseif g0(idis1)>0 && g0(idis2)<0
          x21=x;
          y21=y;
          % g21=g0;
  elseif g0(idis1)>0 && g0(idis2)>0
          x22=x;
          y22=y;
          % g22=g0;
  end
  dete=den(2,2)*den(1,1)-den(1,2)*den(2,1);
  if x11 == 0
     aa=-3.5e-13;
     g11=g0;
     ii=1;
     while any(g11(inddis(1:2))>=0) && ii<10
       c1=((den(2,2)-den(1,2))*aa*ii-(den(2,2)*g0(idis1)-den(1,2)*g0(idis2)))/dete;
       c2=((den(1,1)-den(2,1))*aa*ii-(den(1,1)*g0(idis2)-den(2,1)*g0(idis1)))/dete;
       x11=x+c1*ggt(1)/nono(1) +c2*ggt(2)/nono(2);
       y11=y+c1*ggxd(:,1)/nono(1) +c2*ggxd(:,2)/nono(2);
       g11=switchfun(x11,y11);
       stats(10)=stats(10)+1;
       ii=ii+1;
     end
     if any(g11(inddis(1:2))>=0)
       fprintf('\n  Falta x11 ')
       g11(inddis)
       pause
     end
  end
  if x12 == 0
       aa=3.e-13;
       g12=g0;
       ii=1;
       while (g12(idis1)>=0) || (g12(idis2)<=0) && ii<10
         c1=((-den(2,2)-den(1,2))*aa*ii-(den(2,2)*g0(idis1)-den(1,2)*g0(idis2)))/dete;
         c2=((den(1,1)+den(2,1))*aa*ii-(den(1,1)*g0(idis2)-den(2,1)*g0(idis1)))/dete;
         x12=x+c1*ggt(1)/nono(1) +c2*ggt(2)/nono(2);
         y12=y+c1*ggxd(:,1)/nono(1) +c2*ggxd(:,2)/nono(2);
         g12=switchfun(x12,y12);
         stats(10)=stats(10)+1;
         ii=ii+1;
       end
       if (g12(idis1)>=0) || (g12(idis2)<=0)
           fprintf('\n  Falta x12 ')
           g12(inddis)
           pause
       end
   end
   if x21 == 0
       aa=5.e-13;
       g21=g0;
       ii=1;
       while (g21(idis1)<=0) || (g21(idis2)>=0) && ii<10
          c1=((den(2,2)+den(1,2))*aa-(den(2,2)*g0(idis1)-den(1,2)*g0(idis2)))/dete;
          c2=((-den(1,1)-den(2,1))*aa-(den(1,1)*g0(idis2)-den(2,1)*g0(idis1)))/dete;
          x21=x+c1*ggt(1)/nono(1) +c2*ggt(2)/nono(2);
          y21=y+c1*ggxd(:,1)/nono(1) +c2*ggxd(:,2)/nono(2);
          g21=switchfun(x21,y21);
          stats(10)=stats(10)+1;
          ii=ii+1;
       end
       if (g21(idis1)<=0) || (g21(idis2)>=0)
           fprintf('\n  Falta x21 ')
           g21(inddisout)
           pause
       end
   end
   if x22 == 0
      aa=3.5e-13;
      g22=g0;
      ii=1;
      while any(g22(inddis(1:2))<=0) && ii<10
        c1=((den(2,2)-den(1,2))*aa*ii-(den(2,2)*g0(idis1)-den(1,2)*g0(idis2)))/dete;
        c2=((den(1,1)-den(2,1))*aa*ii-(den(1,1)*g0(idis2)-den(2,1)*g0(idis1)))/dete;
        x22=x+c1*ggt(1)/nono(1) +c2*ggt(2)/nono(2);
        y22=y+c1*ggxd(:,1)/nono(1) +c2*ggxd(:,2)/nono(2);
        g22=switchfun(x22,y22);
        stats(10)=stats(10)+1;
        ii=ii+1;
      end
      if any(g22(inddis(1:2))<=0)
           fprintf('\n  Falta x22 ')
           g22(inddis)
           pause
      end
   end
   if ndis>=2 && Verbose >=3
     fprintf('\n %i discontinuities at this point: %i %i %i', ndis,  inddis)
   end
   f1=zeros(size(y,1),ndis);
   f2=zeros(size(y,1),ndis);
   outputside=zeros(ndis,ndis);
   outputsideout=[0,0];
   f1(:,1)=FUN(x11,y11);
   f2(:,1)=FUN(x21,y21);
   f2(:,2)=FUN(x22,y22);
   f1(:,2)=FUN(x12,y12);
   stats(9)=stats(9)+4;
   % g11=switchfun(x11,y11)
   [xout11,yout11,fout11,gout11,endslid11,~,outputside(1,1),gf11a,gf11b,stats]= ...
        disconflow(FUN,switchfun,x,y,x11,x21,y11,y21,idis1,ggt(1),ggxd(:,1),f1(:,1),f2(:,1),tol,stats,rundata);
   [xout12,yout12,fout12,gout12,endslid12,~,outputside(1,2),gf12a,gf12b,stats]= ...
        disconflow(FUN,switchfun,x,y,x12,x22,y12,y22,idis1,ggt(1),ggxd(:,1),f1(:,2),f2(:,2),tol,stats,rundata);
   [xout21,yout21,fout21,gout21,endslid21,~,outputside(2,1),gf21a,gf21b,stats]= ...
        disconflow(FUN,switchfun,x,y,x11,x12,y11,y12,idis2,ggt(2),ggxd(:,2),f1(:,1),f1(:,2),tol,stats,rundata);
   [xout22,yout22,fout22,gout22,endslid22,~,outputside(2,2),gf22a,gf22b,stats]= ...
        disconflow(FUN,switchfun,x,y,x21,x22,y21,y22,idis2,ggt(2),ggxd(:,2),f2(:,1),f2(:,2),tol,stats,rundata);

   if Verbose>=3
        [gg,~,~]=switchfun(x11,y11);
        gg11=gg(inddis);
        [gg,~,~]=switchfun(x12,y12);
        gg12=gg(inddis);
        [gg,~,~]=switchfun(x21,y21);
        gg21=gg(inddis);
        [gg,~,~]=switchfun(x22,y22);
        gg22=gg(inddis);
        stats(10)=stats(10)+4;
        if gg11(1) >0 || gg11(2)>0 || gg12(1)>0 || gg12(2)<0 || ...
           gg21(1) <0 || gg21(2)>0 || gg22(1)<0 || gg22(2)<0
           fprintf('\n 1 cuatro ges %g %g % g %g ',gg11(1), gg12(1), gg21(1), gg22(1))
           fprintf('\n 2 cuatro ges %g %g % g %g ',gg11(2), gg12(2), gg21(2), gg22(2))
           fprintf('\n discontinuities %i %i',inddis)
        end
   end
    if endslid11>0  && endslid12>0 && outputside(1,1)==outputside(1,2)
       endslid(1)= min(endslid11,endslid12);
    elseif endslid11<0  && endslid12<0
       endslid(1)= max(endslid11,endslid12);
    end
    if endslid21>0  && endslid22>0 && outputside(2,1)==outputside(2,2)
       endslid(2)= min(endslid21,endslid22);
    elseif endslid21<0  && endslid22<0
       endslid(2)= max(endslid21,endslid22);
    end
    if Verbose>=3
       fprintf('\n inddisout %i %i  ', inddis)
       fprintf('\n endslid %g %g %g %g ', endslid11, endslid12, endslid21, endslid22)
       fprintf('\n outputside %g %g %g %g ', outputside(1,1),outputside(1,2),outputside(2,1),outputside(2,2))
    end
    paso=max(1000*eps(x),tol/1000);
    cond11a=outputside(1,1)==0 && outputside(2,1)==0 && outputside(1,2)==1;
    cond11b=outputside(1,1)==0 && outputside(2,1)==2 && outputside(2,2)==1;
    % cond11c=outputside(1,1)==1 && outputside(2,1)==1 && outputside(2,2)==1;


    if endslid(1)>0 && endslid(2)>0  % Exit from both manifolds
      if outputside(2,1)==1
        fout=fout11;
        xout=xout11;
        yout=yout11;
        gout=gout11;
        outputsideout=[1,1];
      else
        fout=fout12;
        xout=xout12;
        yout=yout12;
        gout=gout12;
        outputsideout=[1,2];
      end
      indsliding=0;
      disctype=1;
      return
    elseif endslid(1)<0 && endslid(2)<0  %  Co-dimension 2 sliding
      normgrad=sqrt(ggt(2)^2+ggxd(:,2)'*ggxd(:,2));
      gfxf1=(ggt(2)+ggxd(:,2)'*fout11)/max(eps(1),normgrad);
      gfxf2=(ggt(2)+ggxd(:,2)'*fout12)/max(eps(1),normgrad);
      alfa=gfxf1/(gfxf1-gfxf2);
      fout=(1-alfa)*fout11+alfa*fout12;
      disctype=3;
      xout=x;
      yout=y;
      indsliding=inddis;
      outputsideout=[0,0];
      return
    elseif endslid(1)<0     % Sliding in first manifold
      normgrad=sqrt(ggt(2)^2+ggxd(:,2)'*ggxd(:,2));
      gfxf1=(ggt(2)+ggxd(:,2)'*fout11)/max(eps(1),normgrad);
      gfxf2=(ggt(2)+ggxd(:,2)'*fout12)/max(eps(1),normgrad);
      if gfxf1*gfxf2<0   %  Co-dimension 2 sliding
        disctype=3;
        xout=x;
        yout=y;
        indsliding=inddis;
        endslid(2) =endslid(1);
        alfa=gfxf1/(gfxf1-gfxf2);
        fout=(1-alfa)*fout11+alfa*fout12;
        outputsideout=[0,0];
        return
      else   %  Co-dimension 1 sliding first manifold, exit from second manifold
         disctype=3;
         if gfxf1<0
           fout=fout11;
           xout=xout11;   % +10*paso;
           yout=yout11; %+10*paso*fout;
           gout=gout11;
           %%  REVISAR los gij o goutij y ver si se puede eliminar unos de elloos
           outputsideout=[0,1];
         else
           fout=fout12;
           xout=x12;
           yout=y12;
           gout=gout12;
           outputsideout=[0,2];
         end
         indsliding=idis1;
         return
      end
    elseif endslid(2)<0    % Sliding in second manifold
     normgrad=sqrt(ggt(1)^2+ggxd(:,1)'*ggxd(:,1));
     gfxf1=(ggt(1)+ggxd(:,1)'*fout21)/max(eps(1),normgrad);
     gfxf2=(ggt(1)+ggxd(:,1)'*fout22)/max(eps(1),normgrad);
     if gfxf1*gfxf2<0   %  Co-dimension 2 sliding
       disctype=3;
       alfa=gfxf1/(gfxf1-gfxf2);
       fout=(1-alfa)*fout21+alfa*fout22;
       xout=x;
       yout=y;
       indsliding=inddis;
       endslid(1) =endslid(2);
       outputsideout=[0,0];
       return
     else  % Co-dimension 1 sliding second manifold, exit from first manifold
         disctype=3;
         if gfxf1<0
           fout=fout21;
           xout=xout21;% +10*paso;
           yout=yout21;% +10*paso*fout;
           gout=gout21;
           outputsideout=[1,0];
         else
           fout=fout22;
           xout=xout22;  %  +10*paso;
           yout=yout22; % +10*paso*fout;
           gout=gout22;
           endslid(1)=gfxf2;
           outputsideout=[2,0];
         end
         indsliding=idis2;
         return
     end
    elseif endslid(1)>0    %  Exit from first manifold
     if outputside(1,1)==1   %
       fout=fout21;
       xout=xout21;
       yout=yout21;
       if outputside(2,1)==0     %  Co-dimension 1 sliding in manifold 2, exit from first manifold
          indsliding=idis2;
          endslid(2) =endslid21;
          disctype=3;
          outputsideout=[1,0];
       else                     %  Exi from both manifolds
          disctype=1;
          indsliding=[];
          outputsideout=[1,outputside(2,1)];
       end
       return
     elseif outputside(1,1)==2
       fout=fout22;
       xout=xout22;
       yout=yout22;
       if outputside(2,2)==0        %  Co-dimension 1 sliding in manifold 2, exit from first manifold
          indsliding=idis2;
          endslid(2) =endslid22;
          disctype=3;
          outputsideout=[2,0];
       else                        %  Exi from both manifolds
          disctype=1;
          indsliding=[];
          outputsideout=[outputside(2,2),2];
       end
       return
     end
   elseif endslid(2)>0       %  Exit from second manifold
     if outputside(2,1)==1
       fout=fout11;
       xout=xout11;
       yout=yout11;
       if outputside(1,1)==0       %  Co-dimension 1 sliding in first manifold, exit from second manifold
          indsliding=idis1;
          endslid(1) =endslid11;
          disctype=3;
          outputsideout=[0,1];
       else                        %  Exi from both manifolds
          disctype=1;
          indsliding=[];
          outputsideout=[outputside(1,1),1];
       end
       return
     elseif outputside(2,1)==2
       fout=fout22;
       xout=xout22;
       yout=yout22;
       if outputside(2,2)==0        %  Co-dimension 1 sliding in first manifold, exit from second manifold
          indsliding=idis2;
          endslid(1) =endslid22;
          disctype=3;
          outputsideout=[0,2];
       else                         %  Exi from both manifolds
          disctype=1;
          indsliding=[];
          outputsideout=[2,outputside(2,2)];
       end
       return
     end
    elseif cond11a || cond11b       %  Exi from both manifolds
      xout=xout11;
      yout=yout11;
      fout=fout11;
      gout=gout11;
      indsliding=[];
      disctype=1;
      endslid(1)=endslid11;
      endslid(2) =endslid(1);
      outputsideout=[1,1];
      return
    elseif outputside(1,1)==2 && outputside(1,2)==0 && outputside(2,1)==2  && outputside(2,2)==0
        normgrad=sqrt(ggt(1)^2+ggxd(:,1)'*ggxd(:,1));
     gfxf1=(ggt(1)+ggxd(:,1)'*fout22)/max(eps(1),normgrad);
     gfxf2=(ggt(2)+ggxd(:,2)'*fout12)/max(eps(1),normgrad);
     if gfxf1>0 && gfxf2>0   %  Co-dimension 1 sliding, non unicity
         outputsideout=[2,0];
         fout=fout22;
         xout=x22;
         yout=y22;
         indsliding=idis2;
         endslid=[endslid11, endslid22];
     elseif  gfxf1>0    %  Co-dimension 1 sliding on manifold 2
         outputsideout=[2,0];
         fout=fout22;
         xout=x22;
         yout=y22;
         indsliding=idis2;
         endslid=[endslid21, endslid22];
     elseif  gfxf2>0    %  Co-dimension 1 sliding on manifold 1
         outputsideout=[0,2];
         fout=fout12;
         xout=x12;
         yout=y12;
         indsliding=idis1;
         endslid=[endslid11, endslid12];
     else   %  Co-dimension 2
         a2=-((-gf12b*gf21b+gf12a*gf22b)/(-gf11b*gf21b+gf12b*gf21b+gf12a*gf22a-gf12b*gf22a+gf11b*gf22b-gf12a*gf22b));
         a3=-(( gf12b*gf22a-gf11b*gf22b)/(-gf11b*gf21b+gf12b*gf21b+gf12a*gf22a-gf12b*gf22a+gf11b*gf22b-gf12a*gf22b));
         a4=-(( gf11b*gf21b-gf12a*gf22a)/(-gf11b*gf21b+gf12b*gf21b+gf12a*gf22a-gf12b*gf22a+gf11b*gf22b-gf12a*gf22b));
         fout=a2*f2(:,1)+a3*f1(:,2)+a4*f2(:,2);
         xout=x;
         yout=y;
         indsliding=inddis;
         endslid =[endslid12,endslid22];
         outputsideout=[0,0];

     end
       disctype=3;
       return
  elseif outputside(1,1)==0 && outputside(1,2)==2 && outputside(2,1)==0  && outputside(2,2)==2
         outputsideout=[2,2];
         fout=fout22;
         xout=x22;
         yout=y22;
         indsliding=[];
         endslid=[endslid12, endslid22];
         disctype=0;
         return
  elseif outputside(1,1)==1 && outputside(1,2)==0 && outputside(2,1)==1  && outputside(2,2)==0
      xout=xout11;
      yout=yout11;
      fout=fout11;
      gout=gout11;
      indsliding=[];
      disctype=0;
      endslid=[endslid11, endslid21];
      outputsideout=[1,1];
        return
 end
       fprintf('\n  Caso no contemplado en twodiscon at %g \n',x)
       fprintf('\n inddisout %i %i  ', inddis)
       fprintf('\n endslid %g %g %g %g ', endslid11, endslid12, endslid21, endslid22)
       fprintf('\n outputside %g %g %g %g ', outputside(1,1),outputside(1,2),outputside(2,1),outputside(2,2))
       xout=x;
       yout=y;
       fout=fout11;
       disctype=-5;
       indsliding=inddis;
  end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

 function [xout,yout,fout,gout,disctype, indsliding,endslid,outputsideout,stats]= ...
    threediscon(FUN,switchfun,x,y,tol,gpast,inddispast,inddis,g0,ggt,ggxd,nono,stats,rundata)

%  fprintf('\n entra dos, %i %i  %i %i  %i  %i  %i  %i ', gpast)
    minfortangent=[rundata.minfortangent1,rundata.minfortangent2];
    Verbose=rundata.Verbose;
    % gradcomponents=rundata.gradcomponents;
    % exactgradient=rundata.exactgradient;
     gradswitchfun=rundata.Gradient;

     ndis=size(inddis,2);
     search=true;
     indsal=ndis;
     indfirst1=1;
     indfirst2=2;
     probar=false;
     order=[1:ndis];
     orderinv=order;
     orderred=order(1:ndis-1);

    for veces=1:2
       indsal=order(ndis);
       index=inddis(order(ndis));
       gminus=zeros(size(g0));
       gplus=zeros(size(g0));
       endslid=zeros(1,ndis);
       if g0(index)< 0
          gminus=g0;
          xxminus=x;
          yyminus=y;
       elseif g0(index)> 0
          gplus=g0;
          xxplus=x;
          yyplus=y;
       end

%
%  Compute points at both sides the  switching surface if neccessary
%
       ii=0;
       while ((gminus(index)>=0) && ii < 50)   % Should be ii < 4 for example ?
          paso=2^ii*eps(1);
          yyminus=y-paso*ggxd(:,indsal)/nono(indsal);
          xxminus=x-paso*ggt(indsal)/nono(indsal);
          [gminus,~,~]=switchfun(xxminus,yyminus);
          stats(10)=stats(10)+1;
          ii=ii+1;
          paso1=-paso;
       end
        if ii >= 50
            fprintf('\n Warning!!!  xxminus not reached');
        end

       ii=0;
       while (gplus(index)<=0)  && ii < 50   % Should be ii < 4 for example ?
          paso=2^ii*eps(1);
          yyplus=y+paso*ggxd(:,indsal)/nono(indsal);
          xxplus=x+paso*ggt(indsal)/nono(indsal);
          [gplus,~,~]=switchfun(xxplus,yyplus);
          stats(10)=stats(10)+1;
          ii=ii+1;
          paso1=paso;
       end

       if ii >= 50
            fprintf('\n Warning!!!  xxplus not reached');
       end
       ii=0;
       paso1=paso1/2;
       paso=paso1;
       while paso1 >1.e-19 && ii<=40
         ii=ii+1;
         paso1=paso1/2;
         xm=x+paso*ggt(indsal)/nono(indsal);
         ym=y+paso*ggxd(:,indsal)/nono(indsal);
         [gg,~,~]=switchfun(xm,ym);
         stats(10)=stats(10)+1;
         if gg(index)<0
             xxminus=xm;
             yyminus=ym;
             paso=paso+paso1/2;
         elseif gg(index)>0
             xxplus=xm;
             yyplus=ym;
             paso=paso-paso1/2;
         else
             paso=paso-paso1/2;
         end
       end

       [xminus,yminus,gminus,~,direction,error,~,stats]= ...
       projnew(switchfun,inddis(orderred),xxminus,yyminus,ggt(orderred),ggxd(:,orderred),zeros(ndis-1,1),stats,Verbose);
       indi=find(inddispast==inddis(indsal));
       gpast1=gpast;
       gpast1(indi)=-1;
       [xplus,yplus,gplus,~,direction,error,~,stats]= ...
       projnew(switchfun,inddis(orderred),xxplus,yyplus,ggt(orderred),ggxd(:,orderred),zeros(ndis-1,1),stats,Verbose);

%  fprintf('\n ndis, gpast, %i  %i %i  %i %i  %i %i  %i  %i', ndis, gpast)
       gpast2=gpast;
       gpast2(indi)=1;
       if any(gplus(inddispast)'.*gpast <0)
           ' fallo'
           veces
           ndis
           inddispast
           gpast2
           gplus(inddispast)
           gpast
           pause
       end
       if any(gminus(inddispast(ndis+1:end))'.*gpast1(ndis+1:end) <0)
           ' fallo'
           veces
           ndis
           inddispast
           gpast1(ndis+1:end)
           gminus(inddispast(ndis+1:end))
           gpast
           % pause
       end
       if ndis==3
          [xoutm,youtm,f1,goutm,disctype1, indsliding1,endslid1,outputside1,stats]= ...
             twodiscon(FUN,switchfun,xminus,yminus,tol,inddis(orderred), ...
             gminus,ggt(orderred),ggxd(:,orderred), ...
             nono(orderred),stats,rundata);
          [xoutp,youtp,f2,goutp,disctype2, indsliding2,endslid2,outputside2,stats]= ...
             twodiscon(FUN,switchfun,xplus,yplus,tol,inddis(orderred), ...
             gplus,ggt(orderred),ggxd(:,orderred), ...
             nono(orderred),stats,rundata);
       else
          [xoutm,youtm,f1,goutm,disctype1, indsliding1,endslid1,outputside1,stats]= ...
             threediscon(FUN,switchfun,xminus,yminus,tol,gpast1,inddispast,inddis(orderred), ...
             gminus,ggt(orderred), ggxd(:,orderred),nono(orderred),stats,rundata);

          [xoutp,youtp,f2,goutp,disctype2, indsliding2,endslid2,outputside2,stats]= ...
             threediscon(FUN,switchfun,xplus,yplus,tol,gpast2,inddispast, inddis(orderred), ...
             gplus,ggt(orderred), ggxd(:,orderred),nono(orderred),stats,rundata);

       end

        if disctype1==-7  ||  disctype2==-7
           xout=x;
           yout=y;
           fout=0;
           gout=g0;
           disctype=-7;
           indsliding=inddis;
           outputsideout=[outputside2,0];
           return
        end
%
        [xout,yout,fout,gout,endslid0,disctype,outputside,gf1,gf2,stats]= ...
           disconflow(FUN,switchfun,x,y,xoutm,xoutp,youtm,youtp,inddis(indsal),ggt(indsal),ggxd(:,indsal),f1,f2,tol,stats,rundata);

        % fprintf('\n  ndis, indsliding, , %i %i %i %i %i %i %i %i %i %i %i %i ', ndis,inddis)
        % fprintf('\n  ndis, disctype1, endslid1, %i %i %g %g %g %g %g %g %g %g %g %g', ndis,disctype1, endslid1)
        % fprintf('\n  ndis, disctype2, endslid2, %i %i %g %g %g %g %g %g %g %g %g %g', ndis,disctype2, endslid2)
        % fprintf('\n  ndis, order, %i %i %i %i %i %i %i %i %i %i %i %i %i %i %i ', ndis, order)
        % fprintf('\n  ndis, disctype, %i %i %i %g ', ndis,disctype, outputside,endslid0)

          if (disctype1==-5 && outputside~=2) ||  (disctype2==-5 && outputside~=1)
           xout=x;
           yout=y;
           fout=f1;
           gout=g0;
           disctype=-5;
           indsliding=inddis;
           endslid=[endslid2 1.e-10];
           outputsideout=[outputside1 outputside];
           return
        end

      if outputside == 0  && all(outputside1==0) && all(outputside2==0)
           indsliding=inddis;
           endslid=[endslid2(1:indsal-1), endslid0, endslid2(indsal:end)];
           endslid=[endslid2 endslid0];
           endslid=endslid(orderinv);
           outputsideout=[outputside2(1:indsal-1),outputside,outputside2(indsal:end)];
           disctype=3;
           return
       elseif outputside ~=0
           if outputside==1
             indsliding=indsliding1;
             endslid=[endslid1, endslid0];
             endslid=endslid(orderinv);
             outputsideout=[outputside1, outputside];
             outputsideout=outputsideout(orderinv);
             gaux=gout(inddis(indsal));
             gout=goutm;
             gout(inddis(indsal))=gaux;
             disctype=disctype1;
           elseif outputside==2
             indsliding=indsliding2;
             endslid=[endslid2, endslid0];
             endslid=endslid(orderinv);
             outputsideout=[outputside2, outputside];
             outputsideout=outputsideout(orderinv);
             disctype=disctype2;
             gaux=gout(inddis(indsal));
             gout=goutp;
             gout(inddis(indsal))=gaux;
           else
               ' raro raro'
               indsliding=indsliding2;
               endslid=[endslid2, endslid0];
               outputsideout=[outputside2,outputside];
               disctype=3;
           end
           return
      elseif all(outputside1-outputside2==0)
           gaux=gout(inddis(indsal));
           gout=goutm;
           gout(inddis(indsal))=gaux;
           outputsideout=[outputside2, outputside];
           outputsideout=outputsideout(orderinv);
           indsal=find(outputsideout~=0);
           ndissal=size(indsal,2);
           index=inddis(indsal);
           endslid=[endslid2, endslid0];
           endslid=endslid(orderinv);
           indsliding=inddis;
           indsliding(indsal)=[];
           ggt(indsal)=[];
           ggxd(:,indsal)=[];
           nono(indsal)=[];
           if ndissal==ndis
               disctype=1;
           else
               disctype=3;
           end
           return
      elseif any(outputside1-outputside2~=0)
           endslid1a=[endslid1, endslid0];
           endslid1a=endslid1a(orderinv);
           endslid2a=[endslid2, endslid0];
           endslid2a=endslid2a(orderinv);
           outputside1a=[outputside1, endslid0];
           outputside1a=outputside1a(orderinv);
           outputside2a=[outputside2, endslid0];
           outputside2a=outputside2a(orderinv);
           indsala=indsal;
           indsal=find(outputside1a-outputside2a~=0);
           ndissal=size(indsal,2);
        %  fprintf('\n  ndis, indsliding,  %i %i %i %i %i %i %i %i %i %i %i %i ', ndis,inddis)
        %  fprintf('\n  ndis, outputside1,  %i %i %i %i %i %i %i %i %i %i %i %i ', ndis,outputside1)
        %  fprintf('\n  ndis, outputside2,  %i %i %i %i %i %i %i %i %i %i %i %i ', ndis,outputside2)
        %  fprintf('\n  ndis, disctype1, endslid1, %i %i %g %g %g %g %g %g %g %g %g %g', ndis,disctype1, endslid1)
        %  fprintf('\n  ndis, disctype2, endslid2, %i %i %g %g %g %g %g %g %g %g %g %g', ndis,disctype2, endslid2)
        % fprintf('\n  ndis, order, %i %i %i %i %i %i %i %i %i %i %i %i %i %i %i ', ndis, order)
        %  fprintf('\n  ndis, disctype, %i %i %i %g ', ndis,disctype, outputside,endslid0)

           if ndissal==1  && veces<=2
              order=[1:indsal-1  indsal+1:ndis indsal];
              orderred=order(1:ndis-1);
              orderinv=[1:ndis];
              orderinv(indsal)=ndis;
              orderinv(indsal+1:ndis)=[indsal:ndis-1];
           end
           if ndissal>=2  && veces<=2
              % fprintf('\n ndis1,  indsal, %i %i %i %i %i %i %i %i %i %i %i %i %i  %i ', ndis,indsal, outputside1, outputside)
              % fprintf('\n ndis2,  indsal, %i %i %i %i %i %i %i %i %i %i %i %i %i  %i ', ndis,indsal, outputside2, outputside)
               indfirst1=indsal(1);
               indfirst2=indsal(2);
               aux=[1:ndis];
               ini=find(aux==indfirst1 | aux==indfirst2);
               aux(ini)=[];
               indsal=min(aux);
               ind=[indfirst1  indfirst2 indsal];
               ind1=min(ind);
               ind3=max(ind);
               ll=find(ind~=ind1 & ind~=ind3);
               ind2=ind(ll);
               order=[indfirst1  indfirst2  1:ind1-1 ind1+1:ind2-1 ind2+1:ind3-1  ind3+1:ndis indsal];
               orderred=order(1:ndis-1);
               orderinv=[1:ndis];
               orderinv(indfirst1)=1;
               orderinv(indfirst2)=2;
               if ind1==1 && ind2==2
                   orderinv(3:ind3-1)=[3:3+ind3-4];
                   orderinv(ind3+1:ndis)=[ind3:ndis-1];
               elseif ind1==1
                   orderinv(2:ind2-1)=[3:ind2];
                   orderinv(ind2+1:ind3-1)=[ind2+1:ind3-1];
                   orderinv(ind3+1:ndis)=[ind3:ndis-1];
               else
                   orderinv(1:ind1-1)=[3:3+ind1-2];
                   orderinv(ind1+1:ind2-1)=[4+ind1:ind2+2];
                   orderinv(ind2+1:ind3-1)=[5+ind2:ind3+3];
                   orderinv(ind3+1:ndis)=[ind3+1:ndis];
               end
               orderinv(indsal)=ndis;
           end
           if ndissal>2 || veces >=3
              order=order(order);
              orderred=order(1:ndis-1);
              orderinv=orderinv(orderinv);
              ndissal=1;
           end
           if any(order(orderinv)-[1:ndis])~=0
               indfirst1
               indfirst2
               indsal
               ind1
               ind2
               ind2
               ' mal order '
               order
               orderinv
               pause
           end
           if ndissal>2
               fprintf('\n ndis1,  indsal, %i %i %i %i %i %i %i %i %i %i %i %i %i  %i ', ndis,indsal, outputside1, outputside)
               fprintf('\n ndis2,  indsal, %i %i %i %i %i %i %i %i %i %i %i %i %i  %i ', ndis,indsal, outputside2, outputside)
             xout=x;
             yout=y;
             gout=g0;
             fout=FUN(x,y);
             disctype=-5;
             endslid=-ones(1,ndis);
             outputsideout=zeros(1,ndis);
             indsliding=inddis;
             return
           end
           indsal=indsal(1);
       else
            disctype=3;
            endslid=[endslid2, endslid0];
            outputsideout=[outputside2,outputside];
            indsliding=inddis;
            indsliding(indsal)=[];
            return
        end
    end

   % %%  REVISAR   añadir casos como que salga de una variedad anterior

   % end
         % indsal=find(endslid1>0 & endslid2>0)
       % fprintf('\n aqui, %i  %i %i %g %g %g %g %g %g %g %g %g %g %g %g %g', ndis, veces, indsal, endslid1, endslid2, endslid0)
     xout=x;
     yout=y;
     gout=g0;
     fout=FUN(x,y);
     disctype=-5;
     endslid=[endslid1(1:indsal-1), endslid0, endslid1(indsal:end)];
     outputsideout=[outputside1(1:indsal-1),outputside,outputside1(indsal:end)];
     outputsideout=zeros(1,ndis);
     endslid(indsal)= -1.e-10;
     outputsideout(indsal)=0;
     indsliding=inddis;

     if Verbose >=3
       fprintf('\n 3  discontinuities, x, y, indsliding  %g %g %i %i %i \n',x, y(1),inddisout);
     end
     return
  end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [WRKout,xout,yout,gout,Hout,integration_flow,xx,yy,tdis, ydis,idis,indsliding,nout,npoints,stats]= ...
  FindDiscpro(FUN,switchfun,H,X,Y,WRK,xx,yy,xdis,tdis,ydis,idis,indsliding,...
  nout,npoints,stats,tol,rundata)

% -----------------------------------------------------------------------
% Inside the sliding area, a new discontinuity has been detected in
%  [X, 2*xdis-X]
% Taking the step from XOLD to X with step-size HOLD,
% the discotinuity point is located using the function estirapro
% -----------------------------------------------------------------------
%
%  Utiliza el metodo de la secante.  Afinar la terminacion, teniendo en
%  cuenta la tolerancia del usuario, para reducir iteraciones ???
%

    minfortangent=[rundata.minfortangent1,rundata.minfortangent2];
    Verbose=rundata.Verbose;
    gradcomponents=rundata.gradcomponents;
    xend=rundata.Xend;
    tspan=rundata.tspan;
    exactgradient=rundata.exactgradient;
    doatswitch=rundata.ActionSwitch;
    gradswitchfun=rundata.Gradient;
    Refine=rundata.Refine;
    solyes=rundata.nargout;

  WRKout=WRK;
  Hout=max(H,1.e-9);
  inddis=indsliding;
  ndis=size(inddis,2);
  wt=zeros(1,ndis);
  neq=size(Y,1);
  w=zeros(neq,ndis);
  for i=1:ndis
     if exactgradient  && gradcomponents(inddis(i))==1
        [wt(i),stats]=gradt(switchfun,X,Y,inddis(i),min(1.e-8,tol/10),stats);
        w(:,i)=feval(gradswitchfun,X,Y,inddis(i));
        stats(11)=stats(11)+ 1;
     else
        [wt(i),stats]=gradt(switchfun,X,Y,inddis(i),min(1.e-8,tol/10),stats);
        [w(:,i),stats]=graddif(switchfun,X,Y,inddis(i),min(1.e-8,tol/10),stats);
     end
  end
%
%   Lower extreme of the interval
%
if xdis>X+H
    x0=X+H;
    x1=min(X+1.1*H,xend);
else
  x0=X+0.9*H;
  x1=X+H;
end
  [~,~,~,~,~,~,endslid0,gg0,~,~,stats]=estirapro(FUN,switchfun,inddis,X,Y,WRK,H,x0,stats,wt,w,tol,rundata);
 gout=gg0;
  gg0(inddis)=1000;   %  To eliminate the current sliding surface
  value0=min(abs(gg0));
  % fprintf('\n ite0 disctype, endslid0 % i %g %g %g %g %g %g %g %g %g %g ', endslid0)


%
%   Upper extreme of the interval
%
  [y1,f1,xpro,ypro,disctype,indsliding,endslid1,gg1,isterminal,direction,stats]=...
      estirapro(FUN,switchfun,inddis,X,Y,WRK,H,x1,stats,wt,w,tol,rundata);

  gg1(inddis)=1000;   %  To eliminate the current sliding surface
  gcond=(gg1.*gg0<0).*(gg1.*direction>=0);
  endfilippov= any(endslid1(1:ndis)>0);
  newdiscon=any(gcond);
  ind=0;
  if newdiscon
     ind=find(gcond==1);
  end
  indexit=0;
  if endfilippov
      indexit=find(endslid1(1:ndis)>0);
  end
         % fprintf('\n ite1 disctype, ind, indexit, endslid1 %i %i %i %g %g %g %g %g %g %g %g %g %g ', disctype, ind, indexit, endslid1)
  xout=xpro;
  yout=ypro;
  if disctype==-7  %  Tangent manifolds
         value1=-1;
         switchpoint=3;
         indexit=1;
  elseif endfilippov && newdiscon    % Two kinds of simultaneous switching points
         value1=-min([min(abs(gg1(ind))), abs(min(endslid1(indexit))-minfortangent(1))]);
         value1=-min([min(abs(gg1(ind))), abs(min(endslid1(indexit)))]);
         switchpoint=4;
  elseif newdiscon     % new discontinuity point
         value1=-min(abs(gg1(ind)));
         switchpoint=1;
  elseif endfilippov  % possible end of sliding point
         value1=-abs(min(endslid1(indexit))-minfortangent(1));
         value1=-abs(min(endslid1(indexit)));
         switchpoint=2;
  else
      if Verbose >=0
          ind
          indexit
          fprintf('\n Phantom pro X %g',X)
          fprintf('\n Phantom pro Discon endslid0 !! %30.26e %30.26e %30.26e %30.26e',endslid0);
          fprintf('\n Phantom pro Discon endslid1 !! %30.26e %30.26e %30.26e %30.26e',endslid1);
      end
      xout=X;
      yout=Y;
      integration_flow=2;
      Hout=H/4;
      pause
      return
  end
  valueb=value1;

%   Secant loop, modified to ensure convergence
%
  xx1=x0;  % Lower limit of the interval containing the discontinuity
  xx2=x1;  % Upper limit of the interval containing the discontinuity
  xnew=x1;
  ynew=y1;
  endslid=endslid1;
  if abs(x1-x0) < 10*max(eps(x1),eps(1))  %  22-01-2025
      xnew=x1;   %   17 - 08 - 2022
      if Verbose>=0
        fprintf('\n Warning very small step size in Finddiscpro !!!! %g %g %g %g %g %g',X, x0,x1, Y(1));
      end
  elseif abs(value1)< 1.e-18
      xnew=x1;   %   17 - 08 - 2022
  end

  ii=1;
  value=value1;
   if Verbose>=2
       fprintf('\n Refining discontinuity with secant method in finddiscpro');
   end

  while (abs(xx2-xx1) >= 100*eps(max(abs(x1),1))  || (switchpoint==1 && valueb <= -1.e-6)) && ii< 160 && valueb <= -1.e-14
      if abs(value1-value0)>1.e-15  && ii <=30
       xnew=x1-value1*(x1-x0)/(value1-value0);
     else
       xnew=(xx1+xx2)/2;
     end
     if xnew >=xx2 || xnew <= xx1
       xnew=(xx1+xx2)/2; % If secant method leads out the interval, use bisection
     end
     [ynew,fnew,xplus,yplus,disctype,indsliding1,endslid1,gnew,isterminal,direction,stats]=...
         estirapro(FUN,switchfun,inddis,X,Y,WRK,H,xnew,stats,wt,w,tol,rundata);
  gaux=gnew;

     % fprintf('\n ite g(ind), x1-x0, indsliding %g %g %g %i %i', gnew, xx2-xx1, indsliding1)
     gnew(inddis)=1000;
     gcondp=(gnew.*gg0<=0).*(gnew.*direction>=0);
     gcondp(inddis)=0;
     endfilippov=any(endslid1(1:ndis)>0);
     if endfilippov
         indexit=find(endslid1(1:ndis)>0);
     end
     newdiscon=any(gcondp);
     if newdiscon
         ind=find(gcondp==1);
     end
     if disctype==-7
         value1=-1;
         switchpoint=3;
     elseif (endfilippov && newdiscon) % new discon and end Filipov
         value=-min([min(abs(gnew(ind))), abs(min(endslid1(indexit)))]); % current point is after the discontinuity
      switchpoint=4;
     elseif newdiscon  %  new discon
         value=-max(abs(gnew(ind)));
         switchpoint=1;
     elseif endfilippov  % end Filipov
         value=-abs(min(endslid1(indexit)));
         switchpoint=2;
     elseif switchpoint==1     % current point is before the discontinuity
         value=min(abs(gnew(ind)));
     elseif switchpoint==4       % current point is before the discontinuity
         value=min(min(abs(gnew(ind))), abs(endslid1(1)));
     elseif switchpoint==2  % current point is before the discontinuity
         value=abs(min(endslid1(indexit)))+2*eps(1);
     elseif switchpoint==3  % current point is before the discontinuity
          value=abs(min(endslid1(indexit)));
     else
         value=min(abs(gnew(ind)));
     end
%
%  Updating the interval where the discontinuity is located
%
     if value <= 0
        xx2=xnew;
        f1=fnew;
        xout=xplus;
        yout=yplus;
        indsliding=indsliding1;
        endslid=endslid1;
        valueb=value;
        gout=gaux;
        disctypeout=disctype;
        % if X> 0.014
           % fprintf('\n ite si, ind, indexit, disctype, endslid1 %i %i %i %g %g %g %g %g %g %g %g %g %g %g %g ', ind, indexit,disctype, endslid1)
        % end
         % fprintf('\n endslid tomado %27.25g % g %g %i %g %g %g %i %i %i %i', xnew, x1-x0,value, switchpoint,endslid, indsliding)
        %  fprintf('\n endslid tomado %27.25g % g %g %i %g %g %g %i %i %i %i', value, switchpoint,endslid, indsliding,gaux)
    else
        xx1=xnew;
         % if X> 0.014
           % fprintf('\n ite no, ind,indexit,disctype, endslid1 %i %i %i %g %g %g %g %g %g %g %g %g %g ', ind, indexit, disctype, endslid1)
         % end
       % fprintf('\n endslid no tomado %g %i %g %g %i %i %i %i %i %g', value, switchpoint, endslid1, indsliding1,gaux)
     end
%
%  Updating the two last points for the secant method
%
     x0=x1;
     value0=value1;
     x1=xnew;
     value1=value;
     ii=ii+1;
  end      %end of while

  tdis=[tdis xnew];
  ydis=[ydis; ynew'];

  if size(tspan,2)>2  && solyes>1
       tnew=find(tspan>X & tspan <= xnew);
       for ii=1:size(tnew,2)
           nout=nout+1;
           xtspan=tspan(tnew(ii));
           [Y2]=estirapro(FUN,switchfun,inddis,X,Y,WRK,H,xtspan,stats,wt,w,tol,rundata);
           xx(tnew(ii))=xtspan;
           yy(tnew(ii),:)=Y2';
           print("\n nout tspan",nout, xtspan)
       end
  else
       if Refine>=2
           for irefine=1:Refine-1
                   xrefine=X+(xnew-X)*irefine/Refine;
                   [Y2]=estirapro(FUN,switchfun,inddis,X,Y,WRK,H,xrefine,stats,wt,w,tol,rundata);
                   nout=nout+1;
                   xx(nout)=xrefine;
                   yy(nout,:)=Y2;
                   print("\n nout Refine",nout, xrefine)
           end
       end
       nout=nout+1;
       xx(nout)=xnew;
       yy(nout,:)=ynew;
       fprintf('\n nout normal= %i %g',nout, xnew)
  end

%
%  Numerical discontinuity found at (xnew, ynew)
%
if ii >=160
    if Verbose>=0
     fprintf('\n Warning !!! Too many secant iterations,  %g %g %g %g \n ', ii,value, xx2-xx1, 100*eps(max(abs(x1),1)));
    end
end

if Verbose >=2
     fprintf('\n   Secant finished  %g\n ',xnew);
end

if Verbose >=1
     fprintf('\n  discontinuity found (sliding) at X=%30.20e, disctype=%i, switchpoint=%i, ind, indexit, %i %i %i %i %i %i %i %i %i %i', xnew,  disctype, switchpoint, ind, indexit);
end
% if X>0.029
%     fileid=fopen('ini176.m','w');
%     fprintf(fileid,'\n X= %32.28g;', xnew);
%     fprintf(fileid,'\n Y= [  ...');
%     fprintf(fileid,'\n %32.28g ; ...', Y(1:end-1));
%     fprintf(fileid,'\n %32.28g  ];', Y(end));
%     pause
% end
   % fprintf('\n endslid final %g %g %g %i %g %g %i %i %i %i', xx2-xx1, xnew, value, switchpoint, endslid, indsliding)
disctype=disctypeout;
 if (switchpoint==1 || switchpoint==4) && size(indsliding,2)>size(inddis,2) && isterminal(indsliding(end))<0 % the switching point requires calling the external function
     yout=doatswitch(xnew,ynew);
     xout=xnew;
     integration_flow=5;
     return
   elseif (switchpoint==1 || switchpoint==4) && size(indsliding,2)>size(inddis,2) && isterminal(indsliding(end))==1  % the switching point ends the integration
     integration_flow=-2;
     idis=[idis inddis];
     stats(6)=stats(6)+1;
     if Verbose >=1
        fprintf('\n the switching point ends the integration')
     end
     xout=xnew;
     yout=ynew;
     return
elseif switchpoint==3
     integration_flow=-5;
     idis=[idis inddis];
     stats(6)=stats(6)+1;
     if Verbose >=1
        fprintf('\n the tangent switching point ends the integration')
     end
     xout=xnew;
     yout=ynew;
     return

end
%
%  Once the discontinuity point is computed, the way to proceed
%  is analyzed.
%
  if disctype==-5
      integration_flow=4;
      return
  elseif disctype==-7
      integration_flow=7;
      return
  end
  if switchpoint==1
      integration_flow=2;
      WRKout(:,1)=f1;
      if size(indsliding,2)==size(inddis,2)  %  Transversal discontinuity
         indsliding=inddis;
         idis=[idis, ind];
         if Verbose >=2
            fprintf('\n Transversal discontinuity inside sliding region at X= %g, manifolds=[%i, %i] %i', xnew, indsliding, ind);
         end
         return
      else
         idis=[idis, -ind];
         stats(7)=stats(7)+1;
         if Verbose >=3
            fprintf('\n New sliding point at X= %g, ind= %i, manifolds=%i, %i %i %i %i %i %i %i %i %i %i %i ', xnew, ind, indsliding);
         end

         % xout=xnew;
         % yout=ynew;
         return
      end
  elseif switchpoint==2 % Exit from at least one manifold
      WRKout(:,1)=f1;
      if all(endslid>=0)
         integration_flow=0;
         idis=[idis, -inddis];
         stats(8)=stats(8)+1;
         if Verbose >=3
             fprintf('\n Exit from all sliding at X= %g, % g %g, manifolds=[%i, %i] %i', xnew, xout,endslid, indsliding);
         end
         indsliding=[];
      else
         integration_flow=2;
         idis=[idis, inddis];
         stats(8)=stats(8)+1;
         if Verbose >=3
             fprintf('\n Exit from some manifold sliding at X= %g, endslid= %g  %g , manifolds=%i %i %i', xnew, endslid, indexit);
             % inddis(indexit)
             % indsliding(indexit)=[];
         end
      end

        paso=sign(gout(inddis(indexit))).*max(2*eps(X),min(tol/10, 1.e-8))./max([1,abs(wt(indexit)),norm(w(:,indexit))]);
         xout=xout+paso*wt(indexit);
         yout=yout+paso*w(:,indexit);
        if size(indsliding,2)>size(indexit,2)
           wt(indexit)=[];
           w(:,indexit)=[];
           ll=zeros(1,ndis-size(indexit,2))';
          [ypro,l1,fout,xout,yout,disctype,indsliding1,endslid,gout,isterminal,direction,errorproj,stats]= ...
         proj(FUN,switchfun,indsliding,xout,yout,wt,w,ll,stats,tol,rundata);
        else
             fout=FUN(xout,yout);
        end
            return
   elseif switchpoint==4
       %%  REVISAR   falta el caso en que coincidan una nueva discon con la salida de otra
      if all(endslid >0 ) % End of sliding
         WRKout(:,1)=f1;
         integration_flow=0;
         idis=[idis, -inddis];
         stats(8)=stats(8)+1;
         if Verbose >=3
             fprintf('\n Exit from all sliding and new transversal discontinuity at X= %g, %g, manifolds=[%i, %i]', xnew, endslid, indsliding);
         end
         return
      else
         WRKout(:,1)=f1;
         integration_flow=2;
         idis=[idis, -inddis];
         stats(8)=stats(8)+1;
         if Verbose >=3
             fprintf('\n Exit from some sliding and new discontinuity at X= %g, manifolds=%i, %i %i %i %i %i %i %i %i %i %i ', xnew, indsliding);
             fprintf('\n Exit from some sliding and new discontinuity at X= %g, endslid= %g %g %g %g %g %g %g %g %g %g %g ', xnew, endslid);
             fprintf('\n Exit from some sliding and new discontinuity at X= %g, new discon= %i %i %i %i ', xnew, switchpoint, ind, indexit);
         end
         return
      end
  end

  fprintf('\n Caso no contemplado en finddiscpro %i %g %g %g %g %g %g ', ...
        switchpoint, endslid1, endslid)
       fprintf('\n indsliding %i %i  %i', indsliding, disctype)
   integration_flow=-5;
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [ypro,l1,ff,xout,yout,disctype,indsliding,endslid,gout,isterminal,direction,errorproj,stats]= ...
    proj(FUN,switchfun,inddis,x,y,wt,w,ll,stats,tolrk,rundata)
% -----------------------------------------------------------------------
% This function projects a point (x,y) of the approximated solution onto
% the idis component of the switching surface switchfun
% -----------------------------------------------------------------------
%
% Input arguments
%
%   FUN
%   switchfun
%   idis   components of the switching surface where the solution is sliding
%   x,y    point to be projected
%   w   direction of projection
%   tol   error tolerance for the projection
%   ll   initial value of the parameter
%   stats    statistics vector
%   exactgradient    to specify if there is a function for the gradient
%   tolrk   error tolerance the code is using for the integration
%   gradswitchfun    gradient function, if exactgradient=1
%   minfortangent   bound for endslid to be considered 0
%
% Output arguments
%
%   ypro     projected approximation
%   l1   parameter finally used for the projection
%   xout, yout, point to continue the integration
%   f2  vector field at ypro + l1*w
%   f1  vector field at ypro - l1*w
%   ff  Filippov vector field at the projected point
%   endslid   indicator of exiting or staying into the sliding region
%   gpro   output of switchfun(xout,yout)
%   stats    updated statistics vector
%
%   direction=0;
%  wt=zeros(1,size(ll,1));

    % minfortangent=[rundata.minfortangent1,rundata.minfortangent2];
    Verbose=rundata.Verbose;
    % gradcomponents=rundata.gradcomponents;
    % exactgradient=rundata.exactgradient;
    % gradswitchfun=rundata.Gradient;
  [xpro,ypro,gout,isterminal,direction,errorproj,l1,stats]= ...
     projnew(switchfun,inddis,x,y,wt,w,ll,stats,Verbose);
  if errorproj>0
      ff=0;
      xout=x;
      yout=x;
      disctype=-10;
      indsliding=0;
      endslid=-10;
      return
  end
  [xout,yout,ff,gout,disctype,indsliding,endslid,stats]= ...
     classifypoint(xpro,ypro,inddis,FUN,switchfun,...
     stats,tolrk,rundata) ;
  return
end

%Funcion rkpronew
function [XPH,Y1,gout,WRKout,ERR,disctype,xdis,stagedis,stats]= ...
    rkpronew(FUN,switchfun,idis,X,Y,gxy,WRK,H,stats,wt,w,tol,endslid0,rundata)
% -----------------------------------------------------------------------
% This function advances one step with the DOPRI 5(4) pair
% from X to X+H but  projecting every stage onto the
% sliding manifold
% -----------------------------------------------------------------------
%
%  TODO!!!!   Hay que mejorarla, ajustando la direcci?n de projecci?n
%  w para un caso general.  Ver porque funciona el gradiente peor que [0;1]
%  Controlar posibles discon transversales durante la zona de sliding
%
% Input arguments
%    FUN, switchfun   function handlers for vercot field and switching surfaces
%    H
%    X, Y,  initial point to start this step
%    WRK    vector containing the data of the last accepted step
%    EABS, EREL  absolute and relative error bounds
%    checkall  how sign change of switchfun is checked
%    endslid0   Indicator of type of sliding
%              endslid < 0   pure sliding
%              endslid >=0  tangent sliding
%    stats    vector containing the statistics of the integration
%
% Output arguments
%    WRKout    vector containing the data of the last accepted step
%    XPH, Y1   next integration points
%    ERR   norm of the local error estimation
%    disctype   type of discontinuity point if located (-1 otherwise)
%    xdis    approximate  point where a discontinuity has been located
%    stats  vector containing the statistics of the integration
%

    minfortangent=[rundata.minfortangent1,rundata.minfortangent2];
    Verbose=rundata.Verbose;
    % gradcomponents=rundata.gradcomponents;
    % exactgradient=rundata.exactgradient;
    EABS=rundata.AbsTol;
    EREL=rundata.RelTol;
    XEND=rundata.Xend;
    % gradswitchfun=rundata.Gradient;

A=[0,    0, 0, 0, 0, 0,0; ...
     0.108029, 0,0,0,0,0,0; ...
     0.0405108750, 0.1215326250, 0, 0, 0, 0,0; ...
     0.0607663125, 0.0, 0.1822989375, 0, 0, 0,0; ...
     0.297105016920909930065219608547,  0.0, ...
     -0.969346938437952801300701607363,  1.18312292151704287123548199882, 0, 0,0; ...
     -0.445767719936558689939662812961, 0, 2.74214758450584659845562912716, ...
     -2.34407023022786831138086780967, 0.801260365658580402864901495470, 0,0; ...
     0.166870931891601717285119862416, 0, -0.735371113362101801736678191285, ...
     1.20597299548071395090925872364, -0.136798000000000000000000000000, ...
     0.399325185989786133542299605231,0];

  C=[0.0, 0.108029, 324087.0/2000000.0, 972261.0/4000000.0, 0.510881, 0.75357, 0.9];
  B=[0.0835287062817292866236614389718, 0.0, 0.0, 0.306545998706544449984758902241, ...
      0.267965179973423262607667345489, 0.130936983245107245109927623181, ...
      0.211023131793195755673984690118];
  B1=[-0.000882201938392711047700974918454, 0, 0, 0.632177414748733110758337278349, ...
      -0.282232701759180326509200083357, 0.650937488948839926798563779927, 0];
%
  XPH=X+H;
  WRKout=WRK;
  gout=gxy;
  xdis=X+H;
  ndis=size(idis,2);
  ll=zeros(ndis,1);
  stats(10)=stats(10)+ 1;
  gxy(idis)=1000;

  stagedis=8;
   for K=2:7
     HH =  H*C(K);
     Y1 = Y + (H*WRK(:,1:K-1)*A(K,1:K-1)');
     [~,l1,ff,~,~,disctype,~,endslid1,gyx,~,direction,errorproj,stats]=...
         proj(FUN,switchfun,idis,X+HH,Y1,wt,w,ll,stats,tol,rundata);
     if errorproj >0
         ERR=3.0;
         return
     end
     if endslid1 > 10^5
         ERR=2.0;
         return
     end
     ll=l1;
     WRK(:,K) = ff';
     gyx(idis)=1000;
     auxa= sign(gyx).*sign(gxy)<0;
     auxb=gyx.*direction>=0;
     if ( any(endslid1(1:ndis) > minfortangent(1))) || any(auxa.*auxb)  || disctype==-7
        condtrans=any(auxa.*auxb);
        if condtrans % A new discontinuity has been crossed
           if Verbose >=3
               iaux=find(auxa.*auxb==1);
             fprintf('\n New discontinuity? codtrans, K, iaux , g %i %i %i %g  %g', condtrans, K,iaux,gxy(iaux), gyx(iaux))
           end
           disctype=5;
        else       % possible end of sliding found
            if Verbose >=3
                indexit=find(endslid1(1:ndis) > minfortangent(1));
                fprintf('\n end of sliding? condtrans, stage, indexit, endslid %i %i %i %g %g %g %g %g %g %g', condtrans, K,indexit, endslid1)
           end
           disctype=4;
        end
        ERR=3;
        stagedis=K;
        xdis=X+H*C(K);
        return;
     end


  end  %end of FOR

  EST= 0.0D0;
  Y1 = Y;
  for K=1:7
      EST = EST+H*WRK(:,K)'*(B(K)-B1(K));
%      Y1 = Y1 + (H*WRK(:,K)'*B(K))';
  end
  ERR=max(abs(EST));
  TOL= EABS + EREL* max(abs(Y));
  if ERR > TOL
      XPH=X+H;
      disctype=3;
      return
  end
  [Y1,ff,~,~,disctype,~,endslid1,gyx,~,direction,stats]= ...
      estirapro(FUN,switchfun,idis,X,Y,WRK,H,X+H,stats,wt,w,TOL,rundata);
  % [ypro,~,ff,~,~,~,~,endslid1,gyx,~,direction,errorproj,stats]= ...
  %     proj(FUN,switchfun,idis,X+H,Y1,w,ll,stats,exactgradient,tol,gradswitchfun,gradcomponents,minfortangent,Verbose);
 % fprintf('\n  RKPRO %0.28g ', Y1(1))
  if disctype==-10
         ERR=3.0;
         return
  end

  gyx(idis)=1000;
  auxa= sign(gyx).*sign(gxy)<0;
  auxb=gyx.*direction>=0;
  condtrans=any(auxa.*auxb);
  if any(endslid1 > 10^5)
         ERR=2.0;
         return
  end
  if (any(endslid1(1:ndis) > minfortangent(1))) || any(auxa.*auxb)  || disctype==-7
     xdis=X+H;
     disctype=5;
     WRKout=WRK;
     if Verbose >=3
       fprintf('\n Projecting,  endslid0, endslid1, %i %i', endslid0, endslid1)
       fprintf('\n Projecting, condtrans, H, %i %g', condtrans,H )
%       fprintf('\n Projecting, X, X+H, %30.28g %30.28g %g', X, X+H, TOL )
     end
     return
  end
  % disctype=3;
  XPH=X+H;
  WRK(:,8)=ff;
  WRKout=WRK;

  if ERR > TOL/10 || X+1.1*H>XEND
      disctype=3;
      return
  end
  [~,~,~,~,disctype,~,endslid1,gyx,~,direction,stats]= ...
      estirapro(FUN,switchfun,idis,X,Y,WRK,H,X+1.1*H,stats,wt,w,TOL,rundata);
   if disctype==-10 || disctype==-7
         ERR=3.0;
         return
   end
   gyx(idis)=1000;
   auxa= sign(gyx).*sign(gxy)<0;
   auxb=gyx.*direction>=0;
   condtrans=any(auxa.*auxb);
   if any(endslid1 > 10^5)
         ERR=2.0;
         return
  end
  if (any(endslid1(1:ndis) > minfortangent(1))) || any(auxa.*auxb)
     xdis=X+1.1*H;
     disctype=5;
     if Verbose >=3
       fprintf('\n Projecting plus,  endslid0, endslid1, %i %i', endslid0, endslid1)
       fprintf('\n Projecting plus, condtrans, H, %i %g', condtrans,H )
     end
     return
  end
%  XPH=X+1.1*H;

end %  End of function RKpronew

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Funcion Slide
function [WRKout,xout,yout,gout,Hout,integration_flow,xdis,xx,yy,nout,npoints,stats]= ...
    slide(FUN,switchfun,H,X,Y,WRK,g0,xx,yy,indsliding,endslid, ...
    nout,npoints,stats,rundata)   %Funcion slide
% -----------------------------------------------------------------------
% A Fiipov discontinuity has been detected at X
% This function integrates the problem along the sliding region
%
%       The integration follows until
%               a non sliding point is detected
%               X reaches XEND or
%               a too short stepsize is needed or a maximum number of
%               steps are reached.
% ----------------------------------------------------------------------
%  TODO!!!!   Hay que mejorarla para el caso en que en el primer paso
%  se detecte el punto de salida
%  Podr?a habeer otra discontinuidad en esta region, y
%  la salida podr?a ser distinta  !!!
%
% Input arguments
%    FUN, switchfun   function handlers for vector field and switching surfaces
%    H
%    X, Y,  initial point to start this part of the integration
%    XOLD, YOLD,  penultimate successful integration point
%    XEND    end point of the integration interval
%    WRK    vector containing the data of the last accepted step
%    EABS, EREL  absolute and relative error bounds
%    xx, yy   vectors containing the integration points
%    stats    vector containing the statistics of the integration
%    endslid    variable to indicate if the point is attratctive  (<0),
%         tangent (=0) or transversal (=0)
%    exactgradient    to specify if there is a function for the gradient
%    gradswitchfun  Function handler, computes the gradient of switchfun
%
% Output arguments
%    WRKout    vector containing the data of the last accepted step
%    xx, yy    vectors containing the integration points
%    xout,  yout   integration (successful) point
%    HOLD   las succesful step size
%    XOLD, YOLD,  penultimate successful integration point
%    WRKOLD   vector containing the data of the penultimate accepted step
%    disctype   type of discontinuity point
%    xdis    point where a new discontinuity has been located
%    idis   hypersurface where the discontinuity is located
%    stats  vector containing the statistics of the integration
%

    % minfortangent=[rundata.minfortangent1,rundata.minfortangent2];
    Verbose=rundata.Verbose;
    gradcomponents=rundata.gradcomponents;
    XEND=rundata.Xend;
    tspan=rundata.tspan;
    exactgradient=rundata.exactgradient;
    EABS=rundata.AbsTol;
    EREL=rundata.RelTol;
    gradswitchfun=rundata.Gradient;
    Refine=rundata.Refine;
    solyes=rundata.nargout;

  REJECT=false;
  advance = true;
  xout=X;
  yout=Y;
  Hout=H;
  gout=g0;
  integration_flow=-5;
  WRKout=WRK;
  inddis=indsliding;
  irestart=0;
  ndis=size(inddis,2);
  ll=zeros(ndis,1);
  wt=zeros(1,ndis);
  w=zeros(size(Y,1),ndis);
  tol= EABS + EREL*max(abs(Y));
  if X>=XEND
      integration_flow=-5;
      xdis=X;
      return
  end

  % TOL= EABS + EREL*max(abs(Y));
  % [xout,yout,fout,gout,disctype,indsliding,endslid,stats]= ...
  %    classifypoint(X,Y,indsliding,FUN,switchfun,stats,TOL,rundata);
  % inddis=indsliding;
  % ndis=size(inddis,2);
  %  norma=norm(fout-WRK(:,1),inf)
  %  inddis
  %  ndis

  %%%  REVISAR  si X es mayor que XEND ?
  neq=size(Y,1);
  chunk = min(max(100,50*Refine), Refine+floor((2^13)/neq));
     % fprintf('\n Slide  X= %30.28g',X)
     % fprintf('\n Y= %30.28g  %30.28g  %30.28g  %30.28g  %30.28g',Y)
    % f0=WRK(:,1)'
  while (advance && X < XEND)
     H=min(H,XEND-X);
     TOL= EABS + EREL*max(abs(Y));
     if H < max(5*eps(X),eps(0.001))
        if Verbose >=0
         fprintf('\n Minimum step size  h=%g when sliding attained at X= %g \n  Integration stopped \n', H, X);
        end
        xdis=X;
        integration_flow=-1;
        return;
     end
     if REJECT==false  %  It is not a rejected step
       for i=1:ndis
          if exactgradient  && gradcomponents(indsliding(i))==1  % computing the gradient of the switching manifold
            [wt(i),stats]=gradt(switchfun,X,Y,indsliding(i),min(1.e-8,tol/10),stats);
            w(:,i)=feval(gradswitchfun,X,Y,indsliding(i));
            stats(11)=stats(11)+ 1;
          else
            [wt(i),stats]=gradt(switchfun,X,Y,indsliding(i),min(1.e-8,tol/10),stats);
            [w(:,i),stats]=graddif(switchfun,X,Y,indsliding(i),min(1.e-8,tol/10),stats);
          end
       end
     end
    [XPH,Y1,gout,WRKout,ERR,disctype,xdis,stagedis,stats]=...
        rkpronew(FUN,switchfun,inddis,X,Y,g0,WRK,H,stats,wt,w,TOL,endslid,rundata);
    WRK=WRKout;
    if Verbose>=4
       fprintf('\n Y %g %g %g %g %i',Y(:),disctype)
       fprintf('\n primera etapa %g %g %g %g',WRK(:,1))
       fprintf('\n segunda etapa %g %g %g %g ',WRK(:,2))
       fprintf('\n tercera etapa %g %g %g %g ',WRK(:,3))
       fprintf('\n cuarta etapa %g %g %g %g',WRK(:,2))
    end
    if disctype==3 || XPH==X  % There is not an exit point or it is a first step
        TOL= EABS + EREL*max(abs(Y));
        if (ERR <= TOL)
% ----------------------------------------------------------------------
%       Accepted sliding step
           if Verbose >=2
              fprintf('\n aceptado slide X1, Y1, H, ERR, TOL %8.6g  %e  %e  %e', XPH,norm(Y1), H, ERR, TOL);
           end
% ----------------------------------------------------------------------
%       Update the numerical approximation, the current point, the
%       first evaluation of the RK method at the next step and the
%       next stepsize to be used.
% ----------------------------------------------------------------------

            FAC = min(0.9*(TOL/(ERR+1D-16))^(1./5.), 2.4D0);
            if (REJECT)
              FAC = min(FAC, 1.0D0);
            end
            if size(tspan,2)>2  && solyes>1
               tnew=find(tspan>X & tspan <= XPH);
               for ii=1:size(tnew,2)
                   xtspan=tspan(tnew(ii));
                   [Y2]=estirapro(FUN,switchfun,inddis,X,Y,WRK,H,xtspan,stats,wt,w,TOL,rundata);
                   xx(tnew(ii))=xtspan;
                   yy(tnew(ii),:)=Y2';
                   nout=nout+1;
                   fprintf('\n nout= %i %g',nout, xtspan)
               end
            else
               if nout+Refine > npoints
                  npoints=npoints+chunk;
                  xx=[xx  zeros(1,chunk)];
                  yy=[yy ; zeros(chunk,neq)];
               end
               if Refine>=2
                   for irefine=1:Refine-1
                      xrefine=X+(XPH-X)*irefine/Refine;
                      [Y2]=estirapro(FUN,switchfun,inddis,X,Y,WRK,H,xrefine,stats,wt,w,TOL,rundata);
                      nout=nout+1;
                      xx(nout)=xrefine;
                      yy(nout,:)=Y2;
                      fprintf('\n nout= %i %g',nout, xrefine)
                   end
                end
                nout=nout+1;
                xx(nout)=XPH;
                yy(nout,:)=Y1;
                fprintf('\n nout= %i %g',nout, XPH)
            end
            WRK(:,1) = WRK(: , 8);
            g0=gout;
            stats(3)=stats(3)+1; %  Accepted sliding steps counter
            X       = XPH;
            Y       = Y1;
            H       = FAC*H;
            REJECT  = false;
            if ((X-XEND) + 5.0D0 * max(eps(1.0), eps(X)) > 0.0D0)
                X = XEND;
                yout=Y;
                xout=X;
                integration_flow=-5;
                return;  % End of the integration interval reached
            end
            irestart=0;
        else
% ----------------------------------------------------------------------
%       Rejected sliding step
           if Verbose>= 2
             fprintf('\n  rechazo slide X, H, ERR, TOL %8.4g  %e  %e  %e %i',X,H,ERR, TOL,disctype);
           end
% ----------------------------------------------------------------------
           if (ERR==3.0)
              FAC=0.5;
           else
              FAC = max(0.9*(TOL/(ERR+1D-12))^(1./5.), 0.10D0);
           end
           REJECT  = true;
           H       = FAC*H;
           stats(4)=stats(4)+1;
        end
    else  % Possible exit of sliding detected at this step.
        stats(5)=stats(5)+1;  % Discont. detected counter
        if Verbose >=2
          fprintf('\n rechazo discon slide X, H, disctype, Stage %g %g %i %i', X, H,disctype,stagedis);
        end
        irestart=irestart+1;
        paso=min(max([1000*eps(X),eps(0.01),TOL/10000]),XEND-X);
        if stagedis >7 && ERR <= TOL
               xout=X;
               yout=Y;
               Hout=H;
               integration_flow=3;
               return
        elseif stagedis >7 && ERR > TOL
            FAC = min(0.5,max(0.9*(TOL/(ERR+1D-12))^(1./5.), 0.10D0));
            H=FAC*H;
            REJECT  = true;
        elseif stagedis>=10 || (irestart >= 6 && stagedis==2) || H < max(100*eps(X),eps(0.01)) || (irestart>=4 && X==xout && stagedis <=2 )
            fprintf('\n Bad restarting or problems in slide irestart, disctype, stagedis, %i %i %i %g %g', irestart, disctype, stagedis, X, H)
            pause
            integration_flow=5;
            npasos=2;
            ii=0;
            xout=X;
            yout=Y;
            error=100;
            while error>TOL  || ii<npasos
                xout=xout+paso;
                yout=yout+paso*WRK(:,1);
                [ypro,~,WRK(:,2),xplus,yplus,disctype,indsliding1,endslid,gxy,~,~,errorproj,stats]= ...
                    proj(FUN,switchfun,inddis,xout,yout,wt,w,ll,stats,tol,rundata);
                error=paso*norm(WRK(:,2)-WRK(:,1))/2;
                if errorproj >0
                    fprintf('\n no projection convergence in slide')
                    error=100;
                    paso=paso/2;
                elseif error >TOL
                    paso=max(paso/10,0.9*paso*TOL/error);
                else
                    ii=ii+1;
                    WRK(:,1)=WRK(:,2);
                    paso=min([5*paso,0.95*paso*TOL/error,XEND-X]);
                    if disctype==3
                        if size(indsliding1,2)>ndis
                             inddis
                                indsliding1
                        end
                        inddis=indsliding1;
                        if size(indsliding1,2)<ndis
                            X
                            indsliding
                            indsliding1
                            size(wt)
                        % end
                         index=ismember(indsliding,indsliding1);
                         ndis=size(indsliding1,2);
                         indsliding=indsliding1;
                         wt=wt(index);
                         w=w(:,index);
                         H=paso;
                        g0=gxy;
                        break
                        end
                    elseif disctype==1
                        xout=xplus;
                        yout=yplus;
                        gout=gxy;
                        WRKout=WRK;
                        Hout=H;
                        integration_flow=0;
                        return
                    end
                end
            end

          % REVISAR que X<XEND   y como evitar pasar por classify luego

                % if size(inddis,2)> size(indsliding)
                %         xout=xplus;
                %         yout=yplus;
                %         break
                % else
                %         yout=ypro;
                %         paso=paso*5;
                % end
            if disctype ~=3
              yout=ypro;
              Hout=paso;
              return
            end
            irestart=0;
            X=xout;
            Y=yout;
            H=paso;
        else
            H=xdis-X;
            REJECT  = true;
        end
% ---------------
     end

  end   %  End of While
  if XEND <= X
      integration_flow=-1;
  end
  WRKout=WRK;
  xout=X;
end %  End of function slide

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Funcion ESTIRAPRONEW
function [Y1,f1,xplus,yplus,disctype,indsliding,endslid,gxy,isterminal,direction,stats]= ...
    estirapro(FUN,switchfun,idis,X,Y,WRK,H,XA,stats,wt,w,tol,rundata)

% -----------------------------------------------------------------------
% This function uses the continuous extension  of the step
% [X, X+H] to get an approximation of order five at the
% point XA, with XA in [X,X+H+0.3*H]
% -----------------------------------------------------------------------
%

%   Y1  approximation at XA
%
%
%  Coefficients of the 5th order continuous
%

    %  minfortangent=[rundata.minfortangent1,rundata.minfortangent2];
    % Verbose=rundata.Verbose;
    % gradcomponents=rundata.gradcomponents;
    % exactgradient=rundata.exactgradient;
    % gradswitchfun=rundata.Gradient;


     ndis=size(idis,2);
     ll=zeros(ndis,1);
     t=(XA-X)/H;
%      c1= t-4.25482623019970324911717856546*t^2 + ...
%                8.11020341573537879642017144065*t^3 - ...
%                7.14661687329236236287641040756*t^4 + ...
%                2.37476839403841610219707897135*t^5;
     co(1)= 0.0835287062817292866236614389718+...
           0.10833226382936095050591041754*(t-1)+ ...
           0.94376671763641998485566302463*(t-1)^2 + ...
           3.27141986295009036688531952391*(t-1)^3 + ...
           4.72722509689971814810898444919*(t-1)^4 + ...
           2.37476839403841610219707897135*(t-1)^5;
     co(2) = 0.0d0;
     co(3) = 0.0d0;
%      c4 = 7.93551021432329404292127641510*t^2 - ...
%              23.2538532563247245209857499444*t^3 + ...
%              24.7860177529639518319024202303*t^4 - ...
%              9.16112871225597690385318779877*t^5;
     co(4)= 0.306545998706544449984758902241 ...
        -0.55211188975166266877095507565*(t-1)...
        -4.721230159426937567153330024*(t-1)^2 ...
       -15.7210693670286862319079470108*(t-1)^3 ...
       -21.01962580831593268736351876355*(t-1)^4 ...
        -9.16112871225597690385318779876*(t-1)^5;
%      c5 = -6.37926427286141426113267663301*t^2 + ...
%               27.8656872767412852432264442101*t^3 - ...
%               36.6974115226181735878538005999*t^4 + ...
%               15.4789536987117258683677003683*t^5;

     co(5)=0.267965179973423262607667345489+...
         1.44365568758696219783727880618*(t-1) + ...
        11.82286540877065862510085608089*(t-1)^2 + ...
        35.8655781733858495754882454935*(t-1)^3+ ...
        40.6973569709404557539847012416*(t-1)^4+ ...
        15.4789536987117258683677003683*(t-1)^5;
%      c6 = 4.08744193814364535150016196301*t^2 - ...
%              19.5724043305317507841599511570*t^3 + ...
%              30.2452973037891945586149965449*t^4 - ...
%              14.6293979281559818808452797278*t^5;
     co(6)= 0.130936983245107245109927623181...
        -2.70812954093109281924594200438*(t-1) ...
       -19.45196651227625845774250951659*(t-1)^2 ...
       -44.8851943969347913581527622554*(t-1)^3 ...
       -42.9016923369907148456114020941*(t-1)^4 ...
       -14.6293979281559818808452797278*(t-1)^5;
%      c7= -1.38886164940582188417158317964*t^2 + ...
%              6.85036689437981126549908545057*t^3 - ...
%              11.1872866608426104397872057677*t^4 + ...
%              5.93680454766181681413368818688*t^5;
     co(7)=  0.211023131793195755673984690118+...
         2.70825347926643233967370785603*(t-1) ...
       +11.40656454529611741493932043467*(t-1)^2 ...
       +21.46926572762753764768714424857*(t-1)^3 ...
       +18.4967360774664736308812351667*(t-1)^4 ...
        +5.93680454766181681413368818688*(t-1)^5;
     cont=WRK(:,1:7)*co(1:7)';


%
%  Computation of the approximation at X+t*H
%
  Y1=Y+H*cont;
  [ypro,~,f1,xplus,yplus,disctype,indsliding,endslid,gxy,isterminal,direction,errorproj,stats]= ...
      proj(FUN,switchfun,idis,XA,Y1,wt,w,ll,stats,tol,rundata);
  if errorproj >0
      fprintf('\n no projection convergence in estirapro')
      disctype=-10;
  end
  Y1=ypro;
  end % End of funciton estirapronew

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

  function [xpro,ypro,gpro,isterminal,direction,error,l1,stats]= ...
    projnew(switchfun,inddis,x,y,wt,w,ll,stats,Verbose)
% -----------------------------------------------------------------------
% This function projects a point (x,y) of the approximated solution onto
% the idis component of the switching surface switchfun
% -----------------------------------------------------------------------
%
% Input arguments
%
%   switchfun
%   idis   components of the switching surface where the solution must be
%   projected
%   x,y    point to be projected
%   wt, w   direction of projection
%   tol   error tolerance for the projection
%   ll   initial value of the parameter
%   stats    statistics vector
%
% Output arguments
%
%   xpro, ypro     projected approximation
%   l1   parameter finally used for the projection
%   gpro     output of switchfun(xpro,ypro)
%   stats    updated statistics vector
%   error     indicator of success in the projection
%
  l0=ll;  %  Initial approximation for the parameter
  error=0;
  xpro=x+wt*l0;
  ypro=y+w*l0; %   Initial approximation for the projected solution
  er=1;
  ns=0;   % number of iterations performed
  %%%
  %%%   REVISAR   pasar gpro ini cial como argumento
  %%%
  [gpro,isterminal,direction]=switchfun(xpro,ypro);
  stats(10)=stats(10)+1;

  den=wt'*wt+w'*w;
%
%   Simplified Newton iteration
%
  if abs(gpro(inddis)) <1.e-14
      er=0;
      l1=ll;
  end
  while er>100*eps(1.0) && ns < 39
    l1=l0-den\gpro(inddis);
    era=er;
    er=norm(l1-l0);
    l0=l1;
    xpro=x+wt*l1;
    ypro=y+w*l1;
    ns=ns+1;
    if er > 10 || er>1000*abs(era)  % possible divergence
       xpro=x;
       ypro=y;
       error=1;
       if Verbose >=2
         fprintf('\n Warning!! possible divergence in Newton %g %g %g',x, er, era);
       end
       return
    end
    [gpro,isterminal,direction]=switchfun(xpro,ypro);
    stats(10)=stats(10)+1;
  end

  if ns >= 39   % no convergence
    error=2.0;
    if Verbose >=0
      fprintf(['\n no projection after 39 iter, %g %g %g %g %g %g' ...
          ''], x, gpro(inddis), er, w);
    end
    return
  end
  return
  end
  %   End of function projnew

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [fout,xout,yout,integration_flow,stats]=...
    eulerintegration(FUN,switchfun,H,X,Y,EABS,EREL,XEND,fin,stats,Verbose)

% ----------------------------------------------------------------------
%
% Input arguments
%    FUN, switchfun   function handlers for vercot field and switching surfaces
%    H
%    X, Y,  initial point to start this part of the integration
%    XEND    end point of the integration interval
%    WRK    vector containing the data of the last accepted step
%    EABS, EREL  absolute and relative error bounds
%    xx, yy   vectors containing the integration points
%    stats    vector containing the statistics of the integration
%    eventcontrol    variable to state the control to see if there is a
%         discontinuity
%
% Output arguments
%    WRKout    vector containing the data of the last accepted step
%    xx, yy    vectors containing the integration points
%    xout,  yout   integration (successful) point
%    HOLD   las succesful step size
%    XOLD, YOLD,  penultimate successful integration point
%    WRKOLD   vector containing the data of the penultimate accepted step
%    integration_flow, 1 when a  discontinuity point is detected, 0 otherwhise
%    xdis   approximate point where a discontinuity has been located
%    stats  vector containing the statistics of the integration

  if Verbose >=1
      fprintf('\n Enter euler integration H, X, XEND %g, %g %g', H, X, XEND);
  end
  advance = true; % set to false when XEND is attained
  EJECUTAR = true;
  REJECT  = false;
  UROUND=eps(1.0);
  % xout=X;
  % yout=Y;
  % fout=fin;
  % g0=switchfun(X,Y);
  TOL= EABS + EREL* max(abs(Y));
  H=TOL*10000;
  while (advance)
      if (EJECUTAR) % Executed only at accepted steps
         URO1 = 5.0D0 * UROUND * max(1.0D0, abs(X));
         if ((X-XEND) + URO1 > 0.0D0)
            X = XEND;
            yout=Y;
            xout=X;
            integration_flow=0;
            fout=fin;
            return;  % End of the integration interval reached
         end
         if ((X + H - XEND) > 0.00D0)
             H = XEND - X;
         end
       end
       if H < max(5*eps(X),eps(0.001))
          if Verbose >=0
            fprintf('\n Minimum step size  h=%g attained at X= %g \n  Integration stopped \n', H, X);
          end
          xout=X;
          yout=Y;
          fout=fin;
          integration_flow=-5;
          return;
       end
%
% Euler method
%
        XPH=X+H;
        Y1=Y+ H*fin;
        fout = FUN(XPH , Y1);
        stats(9)=stats(9)+1;
        ERR=H*norm((-fin+fout))/2;
        g1=switchfun(XPH,Y1);
        stats(10)=stats(10)+1;
        fprintf('Euler g1 %g, %g, %g', g1 )
        if (ERR <= TOL)      %  Accepted step
            fprintf('\n Euler aceptado %g, %g, %g', H, X, ERR )
          Y    = Y1;
          X   = XPH;
          FAC = min(0.9*(TOL/(ERR+1D-17))^(1./2.), 2.0D0);
          if (REJECT)
             FAC = min(FAC, 1.0D0);
          end
          H       = FAC*H;
          REJECT  = false;
          EJECUTAR = true;
      else
% ----------------------------------------------------------------------
%       Rejected step
% ----------------------------------------------------------------------
            fprintf('Euler rechazado %g, %g, %g', H, X, ERR )
            FAC = max(0.9*(TOL/(ERR+1D-12))^(1./5.), 0.10D0);
            REJECT  = true;
            H       = FAC*H;
            EJECUTAR=false;
       end
%    end
  end  % end of while
end % End of function eulerintegration

function [ffout,xx,yy,xout,yout,Hout,integration_flow,stats]=...
    rkintegration(FUN,switchfun,H,X,Y,EABS,EREL,xx,yy,XEND,WRK,stats,Verbose)
% -----------------------------------------------------------------------
% This function integrates the problem along a non sliding region
%
%       The integration follows until
%               a discontinuity point is detected; in this case it returns
%               with:
%                   A rough approximation of the discontinuity xdis
%                   A last step [x, x+h] such that  xdis-x-h < 0.15*h
%               X reaches XEND or
%               a too short stepsize is needed or a maximum number of
%                   steps is reached.
% ----------------------------------------------------------------------
%
% Input arguments
%    FUN, switchfun   function handlers for vercot field and switching surfaces
%    H
%    X, Y,  initial point to start this part of the integration
%    XEND    end point of the integration interval
%    WRK    vector containing the data of the last accepted step
%    EABS, EREL  absolute and relative error bounds
%    xx, yy   vectors containing the integration points
%    stats    vector containing the statistics of the integration
%    eventcontrol    variable to state the control to see if there is a
%         discontinuity
%
% Output arguments
%    WRKout    vector containing the data of the last accepted step
%    xx, yy    vectors containing the integration points
%    xout,  yout   integration (successful) point
%    HOLD   las succesful step size
%    XOLD, YOLD,  penultimate successful integration point
%    WRKOLD   vector containing the data of the penultimate accepted step
%    integration_flow, 1 when a  discontinuity point is detected, 0 otherwhise
%    xdis   approximate point where a discontinuity has been located
%    stats  vector containing the statistics of the integration

  if Verbose >=1
      fprintf('\n Enter non discon integration H, X, XEND %g, %g %g', H, X, XEND);
  end
  advance = true; % set to false when XEND is attained or a discontinuity is detected
  EJECUTAR = true;
  REJECT  = false;
  UROUND=eps(1.0);
  xout=X;
  yout=Y;
  % ffout=WRK(:,1);
   ff=WRK(:,1);
  Hout=H;
  TOL= EABS + EREL* max(abs(Y));
  H=TOL;
  yyy=yy';
  while (advance)
   % fprintf('\n Paso H, X, %g  %g', H, X);
   %  for ii=1:1000
      if (EJECUTAR) % Executed only at accepted steps
         URO1 = 5.0D0 * UROUND * max(1.0D0, abs(X));
         if ((X-XEND) + URO1 > 0.0D0)
            X = XEND;
            yout=Y;
            xout=X;
            integration_flow=-5;
            ffout=WRK(:,1);
            yy=yyy';
            return;  % End of the integration interval reached
         end
         if ((X + H - XEND) > 0.00D0)
             H = XEND - X;
         end
       end
       if H < max(5*eps(X),eps(0.001))
          if Verbose >=0
            fprintf('\n Minimum step size  h=%g attained at X= %g \n  Integration stopped \n', H, X);
          end
          yout=Y;
          ffout=WRK(:,1);
          integration_flow=-1;
          return;
       end
%
% CMR54D method
%
        [XPH,Y1,WRKout,ERR,stats]=RK(FUN,X,H,Y,WRK,stats);
        TOL= EABS + EREL* max(abs(Y1));
       if (ERR <= TOL)
% ----------------------------------------------------------------------
%       Accepted step
          if Verbose >=0
             fprintf('\n Paso aceptado H, X, XPH %20.15g   [%20.15g, %20.15g]', H, X, XPH);
          end
% ----------------------------------------------------------------------
          stats(1)=stats(1)+1;  %  Accepted steps counter Naccpt
% ----------------------------------------------------------------------
%       Update the numerical approximation, the current point, the
%       first evaluation of the RK method at the next step and the
%       next stepsize to be used.
% ----------------------------------------------------------------------
%           ff = fout;
          WRK=WRKout;
          ffout=WRK(:,1);
          Y    = Y1;
          X   = XPH;
          xx=[xx X];
          yyy=[yyy , Y];
          %%
%%%   REVISAR
%%%

          FAC = min(0.9*(TOL/(ERR+1D-17))^(1./2.), 2.0D0);
          if (REJECT)
             FAC = min(FAC, 1.0D0);
          end
          H       = FAC*H;
          REJECT  = false;
          EJECUTAR = true;
      else
% ----------------------------------------------------------------------
%       Rejected step
% ----------------------------------------------------------------------
            if Verbose >=3
               fprintf('\nPASO rechazado %g   [%30.20e, %g]', H, X, XPH);
            end
            FAC = max(0.9*(TOL/(ERR+1D-12))^(1./5.), 0.10D0);
            REJECT  = true;
            H       = FAC*H;
            stats(2)=stats(2)+1;  % Normal rejected steps counter Nrejct
            EJECUTAR=false;
       end
%    end
  end  % end of while
end % End of function eulerintegration

%Funcion RK
function [XPH,Y1,WRKout,ERR,stats]=RK(FUN,X,H,Y,WRK,stats)             %Funcion RK
%
%  Advance of one step by the CMR5(4) pair
%
%
% Input arguments
%    FUN, switchfun   function handlers for vercot field and switching surfaces
%    H
%    X, Y,  initial point to start this step
%    WRK    vector containing the data of the last accepted step
%    EABS, EREL  absolute and relative error bounds
%    stats    vector containing the statistics of the integration
%
% Output arguments
%    WRKout    vector containing the data of the last accepted step
%    XPH, Y1   next integration points
%    ERR   norm of the local error estimation
%    stats  vector containing the statistics of the integration
%
  A=[0,    0, 0, 0, 0, 0,0; ...
     0.108029, 0,0,0,0,0,0; ...
     0.0405108750, 0.1215326250, 0, 0, 0, 0,0; ...
     0.0607663125, 0.0, 0.1822989375, 0, 0, 0,0; ...
     0.297105016920909930065219608547,  0.0, ...
     -0.969346938437952801300701607363,  1.18312292151704287123548199882, 0, 0,0; ...
     -0.445767719936558689939662812961, 0, 2.74214758450584659845562912716, ...
     -2.34407023022786831138086780967, 0.801260365658580402864901495470, 0,0; ...
     0.166870931891601717285119862416, 0, -0.735371113362101801736678191285, ...
     1.20597299548071395090925872364, -0.136798000000000000000000000000, ...
     0.399325185989786133542299605231,0];


  C=[0.0, 0.108029, 324087.0/2000000.0, 972261.0/4000000.0, 0.510881, 0.75357, 0.9];
  B=[0.0835287062817292866236614389718, 0.0, 0.0, 0.306545998706544449984758902241, ...
      0.267965179973423262607667345489, 0.130936983245107245109927623181, ...
      0.211023131793195755673984690118];
  B1=[-0.000882201938392711047700974918454, 0, 0, 0.632177414748733110758337278349, ...
      -0.282232701759180326509200083357, 0.650937488948839926798563779927, 0];
  for K=2:7
    HH =  H*C(K);
    Y1 = Y + (H*WRK(:,1:K-1)*A(K,1:K-1)');
    WRK(:,K) = FUN(X + HH , Y1);
  end  %end of FOR
  stats(9)=stats(9)+6;
  EST= 0.0D0;
  Y1 = Y;
  for K=1:7
      EST = EST+H*WRK(:,K)'*(B(K)-B1(K));
      Y1 = Y1 + (H*WRK(:,K)'*B(K))';
  end
  WRKout=WRK;
  ERR=max(abs(EST));

  XPH=X+H;

end % End of funciton RK

function solu=solucion(x)
      E=1000;
      t1=1;
      t2=1+1/E;
      t3=2+1/E;
      t4=2+2/E;
      t7=6+6/E;
 xxdis= [0.0, 1.0, 1.001, 2.001, 2.002, 3.002, 3.003, 4.003, 4.004, 5.004, 5.005, 6.005, 6.006];
      if x <= xxdis(2)
         solu=[ -2*x^2/2+x  -2*x+1];
      elseif x <=xxdis(3)
        solu=[ E*(x-t1)^2-(x-t1)   2*E*(x-t1)-1];
      elseif x <=xxdis(4)
        solu=[ -(x-t2)^2+(x-t2)  -2*(x-t2)+1];
      elseif x <=t4
        solu=[ E*(x-t3)^2-(x-t3)  2*E*(x-t3)-1];
      else
        solu=[ -(x-t7)^2+(x-t7)  -2*(x-t7)+1];
      end
end

