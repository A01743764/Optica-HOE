function V=HOE_Volumetrico(multFile,opts)
% Modelo local de dos ondas, red reflectiva sinusoidal sin absorcion interna.
% Ejecutar V=HOE_Volumetrico; o V=HOE_Volumetrico([],struct('dn',.02));
% No propaga el campo del logo dentro del vidrio ni valida fabricabilidad.
root=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(multFile)
 a=dir(fullfile(root,'resultados_Multicapa_*','multicapa.mat'));
 assert(~isempty(a),'No se encuentra multicapa.mat'); [~,i]=max([a.datenum]); multFile=fullfile(a(i).folder,a(i).name);
end
if nargin<2 || isempty(opts), opts=struct(); end
M=load(multFile); if isfield(M,'M'), M=M.M; end
opts=defaults(opts,struct('dn',.026,'d',M.opts.dFilm,'fractionS',M.opts.fractionS,'figures',true,'shrink',0));
assert(M.nominalOnly && height(M.budget)==4 && height(M.allCases)==412,'Multicapa incompleta');
assert(opts.d>0 && opts.dn>=0 && opts.dn/M.opts.nFilm<.16 && opts.fractionS>=0 && opts.fractionS<=1 && opts.shrink>=0 && opts.shrink<.1);
assert(M.opts.alphaFilm==0,'Este modelo supone fotopolimero sin absorcion');
assert(abs(opts.d-M.opts.dFilm)<1e-12,'Para cambiar espesor nominal regenere multicapa; use barrido de espesor para sensibilidad');
na=M.opts.nAir; n=M.opts.nFilm; lam=M.lambda; th=M.theta; q=na*sin(th); k=2*pi/lam;
% Coordenadas locales: z hacia habitaculo; incidente -z, difractado +z.
ki=k*[q 0 -sqrt(n^2-q^2)]; kd=k*[0 0 n]; K=kd-ki;
period=2*pi/norm(K); slant=atan2d(K(1),K(3));
% K nominal FINAL, despues del procesado. shrink opcional es error residual.
Kr=K; Kr(3)=Kr(3)/(1-opts.shrink); dr=opts.d*(1-opts.shrink);
% Pruebas: cero modulacion, limite Bragg, limite gamma=0, simetria detuning.
assert(reflect(0,0,opts.d)==0); assert(abs(reflect(1e5,0,opts.d)-tanh(1e5*opts.d)^2)<1e-12);
assert(abs(reflect(1e5,1e5,opts.d)-(1e5*opts.d)^2/(1+(1e5*opts.d)^2))<1e-12);
assert(abs(reflect(1e5,2e5,opts.d)-reflect(1e5,-2e5,opts.d))<1e-12);
[s,p,det,td]=response(lam,th,n,na,Kr,opts.dn,dr);
assert(abs(td)<1e-10); if opts.shrink==0, assert(abs(det*dr)<1e-10); end
B=M.budget; B.eta_s=repmat(s,height(B),1); B.eta_p=repmat(p,height(B),1);
B.factor_vol=opts.fractionS*B.F_s*s+(1-opts.fractionS)*B.F_p*p;
B.factor_interfaces=opts.fractionS*B.F_s+(1-opts.fractionS)*B.F_p;
assert(all(B.factor_vol<=B.factor_interfaces+1e-12));
A=M.allCases; A.factor_vol=zeros(height(A),1);
for j=1:height(B), mask=string(A.config)==string(B.config(j)); A.factor_vol(mask)=B.factor_vol(j); end
A.Captura_vol_pct=A.Captura_pct.*A.factor_vol; A.EnergiaUtil_vol_pct=A.EnergiaUtil_pct.*A.factor_vol;
assert(all(A.EnergiaUtil_vol_pct<=A.Captura_vol_pct+1e-10));
nom=A(strcmp(A.Caso,'curvo_comp_ideal'),{'config','Captura_vol_pct','EnergiaUtil_vol_pct','Similitud','Pico_m'});
% Selectividad central: K fijo; orden saliente cambia con angulo y lambda.
ang=linspace(rad2deg(th)-20,rad2deg(th)+20,1601)'; wl=linspace(lam*1e9-60,lam*1e9+60,1601)';
[as,ap,ad,ao]=response(lam,deg2rad(ang),n,na,Kr,opts.dn,dr);
[ws,wp,wd,wo]=response(wl*1e-9,th,n,na,Kr,opts.dn,dr);
% Indices constantes en barrido espectral. No incluye dispersion ni respuesta del ojo.
angleSweep=table(ang,as,ap,ad,ao,'VariableNames',{'angle_air_deg','eta_s','eta_p','detuning_m_inv','output_air_deg'});
spectralSweep=table(wl,ws,wp,wd,wo,'VariableNames',{'lambda_nm','eta_s','eta_p','detuning_m_inv','output_air_deg'});
% Sensibilidad conjunta d efectivo y dn; no modificar Fresnel del modelo anterior.
[dgrid,dngrid]=meshgrid([7.2 10 14 16 18]*1e-6,[.005 .01 .015 .02 .026 .03]);
[es,ep]=response(lam,th,n,na,K,dngrid,dgrid);
T=table(dgrid(:)*1e6,dngrid(:),es(:),ep(:),'VariableNames',{'d_um','dn','eta_s','eta_p'});
sh=(0:.001:.02)'; ss=zeros(size(sh)); sp=ss;
for j=1:numel(sh), Kt=K; Kt(3)=K(3)/(1-sh(j)); [ss(j),sp(j)]=response(lam,th,n,na,Kt,opts.dn,opts.d*(1-sh(j))); end
shrinkSweep=table(100*sh,ss,sp,'VariableNames',{'shrink_pct','eta_s','eta_p'});
% Diagnostico de FWHM de lobulo que contiene maximo (no ancho de eyebox).
widthAngle=[width(ang,as),width(ang,ap)]; widthSpectral=[width(wl,ws),width(wl,wp)];
V=struct('budget',B,'allCases',A,'nominal',nom,'angleSweep',angleSweep,'spectralSweep',spectralSweep,'materialSweep',T,'shrinkSweep',shrinkSweep,'K_m_inv',K,'Kactual_m_inv',Kr,'period_m',period,'slant_deg',slant,'tangentialPeriod_m',2*pi/abs(K(1)),'eta_s',s,'eta_p',p,'widthAngle_deg',widthAngle,'widthSpectral_nm',widthSpectral,'lambda',lam,'theta',th,'opts',opts,'multFile',multFile,'stepFile',M.stepFile,'abDir',M.abDir,'nominalOnly',true,'model','local central lossless reflection grating; scalar power scaling only; no new field propagation');
out=fullfile(root,['resultados_Volumetrico_' datestr(now,'yyyymmdd_HHMMSS')]); mkdir(out); V.out=out;
for f={'budget','allCases','nominal','angleSweep','spectralSweep','materialSweep','shrinkSweep'}, writetable(V.(f{1}),fullfile(out,[f{1} '.csv'])); end
save(fullfile(out,'volumetrico.mat'),'-struct','V','-v7.3');
fprintf('\n=== HOE VOLUMETRICO NOMINAL ===\nPeriodo %.4f nm | inclinacion K %.4f deg | periodo tangencial %.4f um\n',period*1e9,slant,V.tangentialPeriod_m*1e6);
fprintf('eta_s %.6f | eta_p %.6f | detuning*d %.6g\n',s,p,det*dr); fprintf('FWHM angular s/p %.4f %.4f deg; espectral %.4f %.4f nm\n',widthAngle,widthSpectral); disp(nom); fprintf('Pruebas de ondas acopladas superadas. Similitud y pico heredados, NO recalculados.\nResultados: %s\n',out);
if opts.figures
 f=figure('Color','w'); tiledlayout(1,2); nexttile; plot(ang,100*[as ap],'LineWidth',1.5); xline(rad2deg(th),'--'); xlabel('Incidencia en aire (deg)'); ylabel('Eficiencia Bragg (%)'); legend('s','p'); grid on; nexttile; plot(wl,100*[ws wp],'LineWidth',1.5); xline(lam*1e9,'--'); xlabel('Longitud de onda (nm)'); ylabel('Eficiencia Bragg (%)'); legend('s','p'); grid on; saveas(f,fullfile(out,'A_selectividad.png'));
 f=figure('Color','w'); tiledlayout(1,2); nexttile; imagesc(dgrid(1,:)*1e6,dngrid(:,1),100*es); axis xy; colorbar; xlabel('Espesor efectivo (um)'); ylabel('Delta n'); title('s (%)'); nexttile; imagesc(dgrid(1,:)*1e6,dngrid(:,1),100*ep); axis xy; colorbar; xlabel('Espesor efectivo (um)'); ylabel('Delta n'); title('p (%)'); saveas(f,fullfile(out,'B_material.png'));
 f=figure('Color','w'); bar(categorical(string(nom.config)),[nom.Captura_vol_pct nom.EnergiaUtil_vol_pct]); ylabel('Potencia incidente (%)'); legend('Pupila','Util'); grid on; saveas(f,fullfile(out,'C_presupuesto.png'));
 f=figure('Color','w'); plot(100*sh,100*[ss sp],'LineWidth',1.5); xlabel('Contraccion axial residual (%)'); ylabel('Eficiencia Bragg (%)'); legend('s','p'); grid on; saveas(f,fullfile(out,'D_contraccion.png'));
end
end
function [es,ep,det,thetaOut]=response(lam,theta,n,na,K,dn,d)
k=2*pi./lam; qi=na*sin(theta); qd=qi+K(1)./k;
ci=sqrt(max(0,1-(qi/n).^2)); cd=sqrt(max(0,1-(qd/n).^2));
valid=abs(qi)<n & abs(qd)<n; det=(k.*n.*(ci+cd)-K(3))/2;
kappa=pi.*dn./(lam.*sqrt(max(ci.*cd,eps)));
pol=abs(ci.*cd-(qi/n).*(qd/n));
es=reflect(kappa,det,d); ep=reflect(kappa.*pol,det,d);
es=es.*valid; ep=ep.*valid; thetaOut=asind(max(-1,min(1,qd/na))); thetaOut(abs(qd)>na)=NaN;
assert(all(isfinite(es(:))) && all(isfinite(ep(:))) && all(es(:)>=0 & es(:)<=1) && all(ep(:)>=0 & ep(:)<=1));
end
function eta=reflect(kappa,det,d)
% Flux-normalized lossless counterpropagating two-wave solution.
% S=sinh(sqrt(kappa^2-det^2)*d)/sqrt(kappa^2-det^2), analytic continuation.
a=kappa.*d; b=det.*d; g=sqrt(complex(a.^2-b.^2)); S=ones(size(g)); m=abs(g)>1e-7; S(m)=sinh(g(m))./g(m); S(~m)=1+g(~m).^2/6; w=abs(a.*S).^2; eta=w./(1+w);
end
function v=width(x,y)
[m,i]=max(y); v=NaN; if m<=0, return; end
l=find(y(1:i)<m/2,1,'last'); r0=find(y(i:end)<m/2,1,'first'); if isempty(l)||isempty(r0), return; end; r=i+r0-1;
xl=x(l)+(x(l+1)-x(l))*(m/2-y(l))/(y(l+1)-y(l)); xr=x(r-1)+(x(r)-x(r-1))*(m/2-y(r-1))/(y(r)-y(r-1)); v=xr-xl;
end
function s=defaults(s,d)
f=fieldnames(d); for i=1:numel(f), if ~isfield(s,f{i}), s.(f{i})=d.(f{i}); end; end
end
