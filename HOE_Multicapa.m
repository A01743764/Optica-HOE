function M = HOE_Multicapa(stepFile,abDir,opts)
% Presupuesto de potencia de primer paso y diagnostico local de Fresnel.
% HOE_Multicapa; HOE_Multicapa([],[],struct('alphaGlass',10))
% No es trazado de rayos curvo ni TMM coherente ni modelo de Bragg.
% Todos los indices son supuestos reales; alpha es absorcion de INTENSIDAD [1/m].
root=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(stepFile), stepFile=latest(root,'validacion_STEP_*','geometria_STEP_validada.mat'); end
if nargin<2 || isempty(abDir), abDir=fileparts(latest(root,'resultados_Aberraciones_V2_*','aberraciones.mat')); end
if nargin<3 || isempty(opts), opts=struct(); end
opts=defaults(opts,struct('nAir',1,'nGlass',1.5261,'nPVB',1.48,'nFilm',1.505,'nTAC',1.485,'dFilm',16e-6,'dTAC',60e-6,'alphaGlass',0,'alphaPVB',0,'alphaFilm',0,'alphaTAC',0,'etaS',1,'etaP',1,'fractionS',.5,'figures',true));
G=load(stepFile); B=load(fullfile(abDir,'aberraciones.mat'),'metrics','modo','stepFile','images','plotx','ploty');
assert(strcmp(B.modo,'completo'),'Se requiere el barrido completo de aberraciones.');
assert(isfile(B.stepFile),'No se encuentra STEP usado por aberraciones.');
Q=load(B.stepFile,'center','R','lambda','theta','N','x','delta','thickness_m');
for name={'center','R','lambda','theta','N','x','delta','thickness_m'}
 f=name{1}; assert(isequaln(G.(f),Q.(f)),['STEP no coincide: ' f]);
end
clear Q
assert(G.nominalOnly && G.curvedValid && abs(det(G.R)-1)<1e-9,'STEP no validado');
assert(isequal(string(G.layerLabels(:)),["COMPOUND036";"COMPOUND037";"COMPOUND038"]),'Orden de capas inesperado');
assert(all(G.thickness_m>0));
ns=[opts.nAir opts.nGlass opts.nPVB opts.nFilm opts.nTAC]; assert(all(isfinite(ns)&ns>0));
al=[opts.alphaGlass opts.alphaPVB opts.alphaFilm opts.alphaTAC]; assert(all(isfinite(al)&al>=0));
assert(all([opts.etaS opts.etaP opts.fractionS]>=0 & [opts.etaS opts.etaP opts.fractionS]<=1));
assert(opts.dFilm>0 && opts.dTAC>=0);
T=B.metrics; assert(height(T)==103 && all(T.MuestreoOK),'Barrido completo invalido');
assert(all(isfinite(T.EnergiaUtil_pct)) && max(abs(T.Captura_pct.*T.EnergiaROI_pct/100-T.EnergiaUtil_pct))<1e-7,'Balance energetico previo incorrecto');
% Verificaciones de Fresnel (medios no absorbentes, absorcion en trayecto aparte).
[rs,rp,ts,tp]=fresnel(1,1.5,0); assert(max(abs([rs rp ts tp]-[.04 .04 .96 .96]))<1e-12);
[~,rp]=fresnel(1,1.5,sin(atan(1.5))); assert(rp<1e-12);
[rs,rp,ts,tp]=fresnel(1.5,1,1.5*sin(pi/3)); assert(all([rs rp ts tp]==[1 1 0 0]));
[rs,rp,ts,tp]=fresnel(1.5,1.5,.5); assert(max(abs([rs rp ts tp]-[0 0 1 1]))<1e-12);
% Orden desde aire del habitaculo hasta plano activo (mitad del fotopolimero).
% A: cara activa hacia aire. B: TAC hacia aire. C: integrado con TAC hacia vidrio.
% D: integrado con cara activa hacia vidrio. PE retirado; adhesivo no incluido.
ng=opts.nGlass; nf=opts.nFilm; nt=opts.nTAC; na=opts.nAir;
di=G.thickness_m(3); de=G.thickness_m(1); dp=G.thickness_m(2);
paths(1)=path('superficial_activo', [na nf],[0 opts.dFilm/2],[0 opts.alphaFilm]);
paths(2)=path('superficial_TAC',[na nt nf],[0 opts.dTAC opts.dFilm/2],[0 opts.alphaTAC opts.alphaFilm]);
paths(3)=path('integrado_TAC',[na ng nt nf],[0 di opts.dTAC opts.dFilm/2],[0 opts.alphaGlass opts.alphaTAC opts.alphaFilm]);
paths(4)=path('integrado_activo',[na ng nf],[0 di opts.dFilm/2],[0 opts.alphaGlass opts.alphaFilm]);
% No atraviesa PVB ni vidrio exterior para llegar al HOE reflectivo.
qIn=na*sin(G.theta); qOut=0; fS=opts.fractionS;
rows=cell(0,16); interfaceRows=cell(0,9);
for j=1:numel(paths)
 p=paths(j); a=leg(p,qIn); b=leg(p,qOut);
 Fs=a.Ts*b.Ts; Fp=a.Tp*b.Tp; F=fS*Fs+(1-fS)*Fp;
 E=fS*Fs*opts.etaS+(1-fS)*Fp*opts.etaP;
 % OPL geometrico y fase de onda plana no son la misma cantidad.
 rows(end+1,:)={p.name,rad2deg(asin(qIn/nf)),Fs,Fp,F,E,a.walkoff*1e3,a.OPL*1e3,b.OPL*1e3,a.phaseLength*1e3,b.phaseLength*1e3,a.Ts,a.Tp,b.Ts,b.Tp,di*1e3}; %#ok<AGROW>
 for k=1:numel(p.n)-1
  [rs,rp,ts,tp]=fresnel(p.n(k),p.n(k+1),qIn);
  interfaceRows(end+1,:)={p.name,'entrada',p.n(k),p.n(k+1),rad2deg(asin(qIn/p.n(k))),rs,rp,ts,tp}; %#ok<AGROW>
  [rs,rp,ts,tp]=fresnel(p.n(k+1),p.n(k),qOut);
  interfaceRows(end+1,:)={p.name,'salida',p.n(k+1),p.n(k),0,rs,rp,ts,tp}; %#ok<AGROW>
 end
end
budget=cell2table(rows,'VariableNames',{'config','thetaFilm_deg','F_s','F_p','F_mix','F_eta','walkoff_in_mm','OPL_in_mm','OPL_out_mm','phaseLength_in_mm','phaseLength_out_mm','Tin_s','Tin_p','Tout_s','Tout_p','glassInner_mm'});
interfaces=cell2table(interfaceRows,'VariableNames',{'config','leg','n1','n2','theta1_deg','Rs','Rp','Ts','Tp'});
assert(all(budget.F_eta<=budget.F_mix+1e-12 & budget.F_mix<=1+1e-12));
% Propagar presupuesto uniforme a TODOS los casos previos. No recalcular imagen.
% Similitud y profundidad invariantes solo por multiplicacion uniforme del campo.
allCases=table();
for j=1:height(budget)
 Z=T; Z.config=repmat(string(budget.config(j)),height(Z),1);
 Z.factor_interfaces=repmat(budget.F_mix(j),height(Z),1);
 Z.factor_con_eta=repmat(budget.F_eta(j),height(Z),1);
 Z.Captura_incidente_pct=Z.Captura_pct*budget.F_eta(j);
 Z.EnergiaUtil_incidente_pct=Z.EnergiaUtil_pct*budget.F_eta(j);
 assert(all(Z.EnergiaUtil_incidente_pct<=Z.Captura_incidente_pct+1e-10));
 if isempty(allCases), allCases=Z; else, allCases=[allCases;Z]; end; %#ok<AGROW>
end
% Resumen estadistico de las 3 semillas (original y escalado por interfaces).
stat=cell(0,9);
for j=1:height(budget)
 for L=[.5 2]
  for sig=[10 25 50 100 250 500 1000]
   mask=startsWith(string(T.Caso),sprintf('altura_L%.1f_seed',L)) & T.Altura_RMS_nm==sig;
   assert(nnz(mask)==3,'Semillas incompletas'); v=T.EnergiaUtil_pct(mask); z=T.Similitud(mask);
   stat(end+1,:)={char(string(budget.config(j))),L,sig,nnz(mask),mean(z),std(z),mean(v),mean(v)*budget.F_eta(j),std(v)*budget.F_eta(j)}; %#ok<AGROW>
  end
 end
end
stats=cell2table(stat,'VariableNames',{'config','L_mm','altura_nm','n','sim_mean','sim_std','util_ideal_mean_pct','util_inc_mean_pct','util_inc_std_pct'});
% Diagnostico angular local sobre mapa STEP, NO trazado real de interfaces.
% Normales derivadas de h en ejes locales, caras internas paralelas localmente.
[hyx,hyy]=gradient(G.Hg, G.xg, G.yg); normN=sqrt(1+hyx.^2+hyy.^2);
ci=(sin(G.theta)*hyx+cos(G.theta))./normN; co=1./normN;
% Incidente k=(sin(theta),0,-cos(theta)); salida central k=(0,0,1).
qi=na*sqrt(max(0,1-min(1,max(0,ci)).^2)); qo=na*sqrt(max(0,1-co.^2));
local=struct(); localRows=cell(0,5);
for j=1:numel(paths)
 a=leg(paths(j),qi); b=leg(paths(j),qo);
 fm=fS*a.Ts.*b.Ts+(1-fS)*a.Tp.*b.Tp;
 local.(paths(j).name)=fm;
 localRows(end+1,:)={paths(j).name,min(fm,[],'all'),mean(fm,'all'),max(fm,[],'all'),std(fm,1,'all')}; %#ok<AGROW>
end
localSummary=cell2table(localRows,'VariableNames',{'config','Fmin','Fmean','Fmax','Fstd'});
% Transmision ambiental directa (laminado original sin HOE, sin reflexiones multiples).
ambient=path('laminado_sin_HOE',[na ng opts.nPVB ng na],[0 di dp de 0],[0 opts.alphaGlass opts.alphaPVB opts.alphaGlass 0]);
ang=(0:80)'; aa=leg(ambient,na*sind(ang)); ambientTable=table(ang,aa.Ts,aa.Tp,(aa.Ts+aa.Tp)/2,'VariableNames',{'angle_deg','Ts','Tp','T_unpolarized'});
% Barrido de incidencia: solo factor de interfaces, NO respuesta angular Bragg.
angleTable=table(ang); for j=1:numel(paths)
 a=leg(paths(j),na*sind(ang)); b=leg(paths(j),0);
 angleTable.(paths(j).name)=fS*a.Ts*b.Ts+(1-fS)*a.Tp*b.Tp;
end
% Sensibilidad al espesor interior: OPL y desplazamiento, no aberracion de cuña.
th=linspace(G.thicknessRange_m(3,1),G.thicknessRange_m(3,2),21)';
if max(th)-min(th)<1e-12, th=di*(1+linspace(-.02,.02,21)'); end
cg=sqrt(1-(qIn/ng)^2); thicknessScan=table(th*1e3,th*tan(asin(qIn/ng))*1e3,ng*th/cg*1e3,ng*th*cg*1e3,'VariableNames',{'glass_mm','walkoff_mm','OPL_in_mm','phaseLength_in_mm'});
M=struct('budget',budget,'interfaces',interfaces,'allCases',allCases,'stats',stats,'local',local,'localSummary',localSummary,'ambient',ambientTable,'angleSweep',angleTable,'thicknessScan',thicknessScan,'opts',opts,'paths',paths,'stepFile',stepFile,'abDir',abDir,'lambda',G.lambda,'theta',G.theta,'thickness_m',G.thickness_m,'thicknessRange_m',G.thicknessRange_m,'nominalOnly',true,'model','first-pass scalar power budget; uniform field scaling; no Bragg or new wave propagation');
out=fullfile(root,['resultados_Multicapa_' datestr(now,'yyyymmdd_HHMMSS')]); mkdir(out); M.out=out;
for name={'budget','interfaces','allCases','stats','localSummary','ambient','angleSweep','thicknessScan'}
 f=name{1}; writetable(M.(f),fullfile(out,[f '.csv']));
end
save(fullfile(out,'multicapa.mat'),'-struct','M','-v7.3');
if opts.figures
 fig=figure('Color','w'); bar(categorical(budget.config),100*[budget.F_s budget.F_p budget.F_mix]); ylabel('Transmision ida y vuelta (%)'); legend('s','p','mezcla','Location','best'); grid on; saveas(fig,fullfile(out,'A_presupuesto.png'));
 fig=figure('Color','w'); hold on; for j=1:numel(paths), plot(ang,100*angleTable.(paths(j).name),'DisplayName',paths(j).name); end; xlabel('Incidencia aire (deg)'); ylabel('Factor interfaces (%)'); grid on; legend('Interpreter','none','Location','best'); saveas(fig,fullfile(out,'B_angular.png'));
 fig=figure('Color','w'); plot(ang,100*[ambientTable.Ts ambientTable.Tp ambientTable.T_unpolarized]); xlabel('Incidencia (deg)'); ylabel('Transmision directa (%)'); legend('s','p','no polarizada'); grid on; saveas(fig,fullfile(out,'C_ambiental.png'));
 fig=figure('Color','w'); tiledlayout(2,2); for j=1:numel(paths), nexttile; imagesc(G.xg*1e3,G.yg*1e3,100*local.(paths(j).name)); axis image xy; colorbar; title(paths(j).name,'Interpreter','none'); xlabel('x mm'); ylabel('y mm'); end; saveas(fig,fullfile(out,'D_Fresnel_local.png'));
 fig=figure('Color','w'); tiledlayout(1,2); for k=1:2, nexttile; hold on; L=[.5 2]; for j=1:numel(paths), mask=strcmp(stats.config,paths(j).name)&stats.L_mm==L(k); errorbar(stats.altura_nm(mask),stats.util_inc_mean_pct(mask),stats.util_inc_std_pct(mask),'-o','DisplayName',paths(j).name); end; xlabel('Altura RMS nm'); ylabel('Energia util / incidente (%)'); title(sprintf('L %.1f mm',L(k))); grid on; legend('Interpreter','none'); end; saveas(fig,fullfile(out,'E_sensibilidad.png'));
end
fprintf('\n=== MULTICAPA: PRESUPUESTO NOMINAL DE PRIMER PASO ===\n'); disp(budget); disp(localSummary);
disp(allCases(strcmp(allCases.Caso,'curvo_comp_ideal'),{'config','Captura_incidente_pct','EnergiaUtil_incidente_pct','Similitud','Pico_m'}));
fprintf('Pruebas Fresnel superadas. Sin Bragg, fase interna variable, fantasmas ni trazado curvo.\nResultados: %s\n',out);
end
function p=path(name,n,d,alpha)
p=struct('name',name,'n',n,'d',d,'alpha',alpha);
end
function a=leg(p,q)
% q=n_air sin(theta_air), conservado en interfaces paralelas.
a=struct('Ts',ones(size(q)),'Tp',ones(size(q)),'walkoff',zeros(size(q)),'OPL',zeros(size(q)),'phaseLength',zeros(size(q)));
for k=2:numel(p.n)
 [~,~,ts,tp]=fresnel(p.n(k-1),p.n(k),q);
 c=sqrt(max(0,1-(q/p.n(k)).^2)); cSafe=max(c,eps);
 loss=exp(-p.alpha(k)*p.d(k)./cSafe);
 a.Ts=a.Ts.*ts.*loss; a.Tp=a.Tp.*tp.*loss;
 a.walkoff=a.walkoff+p.d(k)*(q/p.n(k))./cSafe;
 a.OPL=a.OPL+p.n(k)*p.d(k)./cSafe;
 a.phaseLength=a.phaseLength+p.n(k)*p.d(k).*c;
end
end
function [Rs,Rp,Ts,Tp]=fresnel(n1,n2,q)
c1=sqrt(max(0,1-(q/n1).^2)); c2=sqrt(max(0,1-(q/n2).^2));
valid=abs(q)<min(n1,n2); Rs=ones(size(q)); Rp=Rs;
Rs(valid)=((n1*c1(valid)-n2*c2(valid))./(n1*c1(valid)+n2*c2(valid))).^2;
Rp(valid)=((n2*c1(valid)-n1*c2(valid))./(n2*c1(valid)+n1*c2(valid))).^2;
Ts=1-Rs; Tp=1-Rp;
end
function s=defaults(s,d)
f=fieldnames(d); for k=1:numel(f), if ~isfield(s,f{k}), s.(f{k})=d.(f{k}); end; end
end
function p=latest(root,pattern,name)
d=dir(fullfile(root,pattern,name)); assert(~isempty(d),['No se encuentra ' name]); [~,i]=max([d.datenum]); p=fullfile(d(i).folder,d(i).name);
end
