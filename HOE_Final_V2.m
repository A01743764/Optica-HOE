function F = HOE_Final_V2(intFile,refFile,cadFile,opts)
% Integrador de resultados validados. No reoptimiza ni simula nuevamente.
% F=HOE_Final_V2; o indique MAT integrado (padding512), MAT padding256, STL.
% STL original en mm, solo visual. No publicar CAD sin permiso.
root=fileparts(mfilename('fullpath'));
if nargin<1||isempty(intFile), intFile=fullfile(root,'resultados_Propagacion_Integrada_20261204_085317','propagacion_integrada.mat'); end
if nargin<2||isempty(refFile), refFile=fullfile(root,'resultados_Propagacion_Integrada_20261204_074236','propagacion_integrada.mat'); end
if nargin<3, cadFile=fullfile(root,'parabrisas.stl'); end
if ~isempty(cadFile)&&~isfile(cadFile)&&isfile(fullfile(root,cadFile)), cadFile=fullfile(root,cadFile); end
if nargin<4||isempty(opts), opts=struct; end
if ~isfield(opts,'visible'), opts.visible='on'; end
if ~isfield(opts,'dpi'), opts.dpi=200; end
if ~isfield(opts,'saveFig'), opts.saveFig=true; end
if ~isfield(opts,'requirePadding'), opts.requirePadding=true; end
if ~isfield(opts,'convergenceDir'), opts.convergenceDir=root; end
intFile=resolve(intFile,root); Q=load(intFile);
V=load(resolve(Q.volFile,root)); M=load(resolve(V.multFile,root)); G=load(resolve(Q.stepFile,root));
S=load(resolve(Q.matFile,root),'lambda','W','N','dx','D','eyeDist','theta','x','xv','T','Te','phi','pupilRadius','capture','score1','capture0','score0','history','depths','axial','axial0','logoW','logoH');
assert(Q.nominalOnly && V.nominalOnly && G.nominalOnly && G.curvedValid);
assert(abs(V.opts.dn-.026)<1e-12 && V.opts.shrink==0 && abs(V.opts.d-16e-6)<1e-12,'Seleccione escenario volumetrico nominal.');
for c={'lambda','W','N','dx','D','eyeDist','theta','x','pupilRadius'}, k=c{1}; assert(isequaln(G.(k),S.(k)),['Incompatible: ' k]); end
assert(isequaln(Q.x,S.x)&&isequaln(Q.R,G.R)&&isequaln(Q.center,G.center));
assert(isequaln(G.thickness_m,M.thickness_m));
assert(abs(Q.lambda-V.lambda)<1e-15 && abs(V.theta-G.theta)<1e-12);
assert(abs(det(G.R)-1)<1e-10 && norm(G.R*G.R'-eye(3),'fro')<1e-10);
T=Q.metrics; keys=string(T.Caso); i=find(keys=="integrado_STEP_precomp"); p=find(keys=="plano_referencia"); u=find(keys=="integrado_sin_comp");
assert(isequal(keys(:),["plano_referencia";"integrado_sin_comp";"integrado_cuadratico";"integrado_STEP";"integrado_STEP_precomp"]) && numel(i)==1 && numel(p)==1 && numel(u)==1);
b=V.budget(string(V.budget.config)=="integrado_activo",:); assert(height(b)==1);
assert(abs(Q.factorVol-b.factor_vol)<1e-12 && all(abs(T.FactorVol(keys~="plano_referencia")-Q.factorVol)<1e-12));
assert(all(isfinite(T.Similitud)) && all(isfinite(T.EnergiaUtil_incidente_pct)));
assert(max(abs(T.Captura_incidente_pct.*T.ROI_pct/100-T.EnergiaUtil_incidente_pct))<1e-8);
assert(max(abs(T.Captura_escalar_pct.*T.FactorVol-T.Captura_incidente_pct))<1e-8);
assert(abs(T.Similitud(p)-S.score1)<1e-7 && abs(T.Captura_escalar_pct(p)/100-S.capture)<1e-7);
assert(isequal(size(Q.phiCompIntegrada),[S.N S.N]) && all(isfinite(Q.phiCompIntegrada(:))));
assert(all(isfinite(Q.axial(:))) && all(isfinite(Q.axialFine(:))));
for j=1:height(T), I=Q.images.(char(keys(j))); assert(all(isfinite(I(:))) && all(I(:)>=0)); [~,im]=max(Q.axial(j,:)); assert(abs(T.Pico_m(j)-Q.depths(im))<1e-10); end
assert(abs(T.PicoFino_m(i)-2)<=.05 && T.Similitud(i)>=.85 && T.EnergiaUtil_incidente_pct(i)>=26.57,'Criterios nominales no cumplidos');
% Comparacion de padding a precision completa. No se acepta una copia del mismo caso.
C=table(); paddingPassed=false;
if ~isempty(refFile)
 try, refFile=resolve(refFile,root); A=load(refFile,'metrics','opts','volFile','stepFile','matFile');
 catch ME, if opts.requirePadding, rethrow(ME); else, A=[]; warning('%s',ME.message); end, end
 if ~isempty(A)
  assert(Q.opts.padding==512 && A.opts.padding==256,'Se requieren padding512 y padding256 respectivamente.');
  assert(strcmp(resolve(A.volFile,root),resolve(Q.volFile,root)) && strcmp(resolve(A.stepFile,root),resolve(Q.stepFile,root)) && strcmp(resolve(A.matFile,root),resolve(Q.matFile,root)),'Entradas diferentes en prueba padding');
  [ok,j]=ismember(keys,string(A.metrics.Caso)); assert(all(ok)); a=A.metrics(j,:);
  ds=abs(T.Similitud-a.Similitud); de=abs(T.EnergiaUtil_incidente_pct-a.EnergiaUtil_incidente_pct); dz=abs(T.Pico_m-a.Pico_m); df=abs(T.PicoFino_m-a.PicoFino_m); fineOK=(isnan(T.PicoFino_m)&isnan(a.PicoFino_m)) | df<=.005+1e-12;
  pass=ds<.001 & de<.1 & dz<=.005+1e-12 & fineOK;
  C=table(keys,ds,de,dz,df,pass,'VariableNames',{'Caso','DeltaSim','DeltaEnergia_pp','DeltaPico_m','DeltaPicoFino_m','Pasa'}); paddingPassed=all(pass);
 end
end
if opts.requirePadding, assert(paddingPassed,'Convergencia padding no demostrada.'); end
% Importar CSV de convergencia plana; no confundir con convergencia integrada.
conv=struct; for c={'mallas','iteraciones','semillas'}, k=c{1}; f=fullfile(opts.convergenceDir,['comparacion_' k '.csv']); if isfile(f), conv.(k)=readtable(f); else, warning('Falta %s; figura de convergencia parcial.',f); end, end
% Sensibilidad previa: modelo escalar, NO tolerancia de fabricacion integrada.
B=load(resolve(fullfile(V.abDir,'aberraciones.mat'),root),'metrics'); AB=B.metrics;
assert(height(AB)==103,'Se requiere barrido completo de aberraciones.');
stat=M.stats(string(M.stats.config)=="integrado_activo",:);
assert(height(stat)==14 && all(stat.n==3));
% Coordenadas virtuales exactas de recorte guardado por propagacion integrada.
xv=(-S.N/2:S.N/2-1)*S.lambda*(S.D+S.eyeDist)/S.W;
ix=abs(xv)<=.03; iy=abs(xv)<=.015; xx=xv(ix); yy=xv(iy);
I=Q.images.(char(keys(i))); assert(isequal(size(I),[nnz(iy),nnz(ix)]));
% El CAD conserva su marco original. Pelicula se supone sustituye 76 um de PVB
% para conservar espesor externo (hipotesis de empaquetado, no calculo industrial).
assert(G.thickness_m(2)>M.opts.dTAC+M.opts.dFilm);
stack=table(["Vidrio exterior";"Interlamina restante (PVB supuesto)";"TAC";"Bayfol activo";"Vidrio interior"],[G.thickness_m(1);G.thickness_m(2)-M.opts.dTAC-M.opts.dFilm;M.opts.dTAC;M.opts.dFilm;G.thickness_m(3)]*1e3,[M.opts.nGlass;M.opts.nPVB;M.opts.nTAC;M.opts.nFilm;M.opts.nGlass],'VariableNames',{'Material','Espesor_mm','n_nominal'});
lim={ 'Modelo escalar hibrido: capas localmente paralelas y pantalla STEP conformal.'; 'No trazado exacto por interfaces curvas enterradas ni variacion espacial de espesor.'; 'Kogelnik central: no red local variable, respuesta compleja ni eficiencia angular espacial.'; 'Indices y materiales supuestos; absorcion nula; iluminacion plana uniforme.'; 'Sin reflexiones multiples, fantasmas, dispersion, ni polarizacion vectorial espacial.'; 'Contraccion residual cero por diseno; precompensacion de grabacion no demostrada.'; 'Observador fijo; sin eyebox industrial ni prueba retinal.'; 'Orientacion habitaculo aceptada nominalmente, no certificada por ensamblaje.'; 'Integracion fisica y tolerancias no verificadas experimentalmente.'; 'Pelicula sustituye 76 um de PVB solo como hipotesis de empaquetado.'; 'Potencia relativa al area iluminada ideal; no brillo absoluto ni seguridad laser.'};
final=T(i,:); F=struct('final',final,'metrics',T,'paddingComparison',C,'paddingPassed',paddingPassed,'convergence',conv,'stack',stack,'limitations',{lim},'integratedFile',intFile,'referenceFile',refFile,'volFile',Q.volFile,'stepFile',Q.stepFile,'matFile',Q.matFile,'phiCompIntegrada',Q.phiCompIntegrada,'images',Q.images,'xVirtual_m',xx,'yVirtual_m',yy,'axial',Q.axial,'axialFine',Q.axialFine,'depths',Q.depths,'fine',Q.fine,'lambda',S.lambda,'W',S.W,'N',S.N,'dx',S.dx,'D',S.D,'eyeDist',S.eyeDist,'theta',S.theta,'pupilRadius',S.pupilRadius,'center',G.center,'R',G.R,'Hessian',G.Hessian,'principalRadius_m',G.principalRadius_m,'K_m_inv',V.K_m_inv,'period_m',V.period_m,'eta_s',V.eta_s,'eta_p',V.eta_p,'nominalOnly',true,'model',Q.model);
F.stepGrid=struct('xg',G.xg,'yg',G.yg,'Hg',G.Hg); F.volumeBudget=V.budget; F.sensitivity=stat; F.angleSweep=V.angleSweep; F.spectralSweep=V.spectralSweep; F.shrinkSweep=V.shrinkSweep; F.targetCrop=S.Te(iy,ix);
out=fullfile(root,['resultados_Final_V2_' datestr(now,'yyyymmdd_HHMMSS')]); mkdir(out); F.out=out;
% Guardar datos antes de dibujar para que fallo grafico no borre resultados.
save(fullfile(out,'HOE_Final_V2.mat'),'-struct','F','-v7.3'); writetable(T,fullfile(out,'metricas_finales.csv')); writetable(stack,fullfile(out,'laminado_propuesto.csv')); if ~isempty(C), writetable(C,fullfile(out,'convergencia_padding.csv')); end
writetable(stat,fullfile(out,'sensibilidad_previa.csv')); writetable(V.budget,fullfile(out,'presupuesto_volumetrico.csv'));
fid=fopen(fullfile(out,'resumen_final.txt'),'w'); assert(fid>0); fprintf(fid,'HOE VITRO V2 - MODELO NOMINAL\nFuente: %s\nPadding validado: %d\nLambda %.1f nm; incidencia %.2f deg; HOE %.1f mm; logo %.1f mm\nPico fino %.3f m; similitud %.8f; captura %.6f %% ; energia util %.6f %%\nPeriodo %.4f nm; eta s %.6f; eta p %.6f\n',intFile,paddingPassed,S.lambda*1e9,rad2deg(S.theta),S.W*1e3,S.logoW*1e3,final.PicoFino_m,final.Similitud,final.Captura_incidente_pct,final.EnergiaUtil_incidente_pct,V.period_m*1e9,V.eta_s,V.eta_p); fprintf(fid,'\nLIMITACIONES:\n'); fprintf(fid,'%s\n',lim{:}); fclose(fid);
disp(T); disp(C); fprintf('FINAL: similitud %.8f | energia util %.6f %% | pico %.3f m\nResultados: %s\n',final.Similitud,final.EnergiaUtil_incidente_pct,final.PicoFino_m,out);
% Figuras independientes: exportacion tolerante a fallos de cada panel.
labels={'Plano','Sin compensar','Cuadratica','STEP','STEP + precomp.'};
for fnum=1:15
 try
  f=figure('Color','w','Visible',opts.visible,'Position',[50 50 1440 810]);
  switch fnum
   case 1
    tiledlayout(1,2); nexttile; imagesc(xv*1e3,xv*1e3,S.Te); axis image xy; xlim([-30 30]); ylim([-15 15]); title('Objetivo'); xlabel('x (mm)'); ylabel('y (mm)'); nexttile; imagesc(xx*1e3,yy*1e3,I/max(I(:))); axis image xy; title(sprintf('Reconstruccion final | similitud %.4f',final.Similitud)); xlabel('x (mm)'); ylabel('y (mm)'); colormap([zeros(256,1) linspace(0,1,256)' zeros(256,1)]); sgtitle('Logo virtual a 2 m: intensidad normalizada por panel'); name='01_reconstruccion';
   case 2
    tiledlayout(2,3); mx=max(cellfun(@(k)max(Q.images.(k),[],'all'),cellstr(keys))); for j=1:5, nexttile; imagesc(xx*1e3,yy*1e3,Q.images.(char(keys(j)))); axis image xy; clim([0 mx]); title(labels{j}); xlabel('mm'); ylabel('mm'); end; colormap gray; colorbar; sgtitle('Comparacion: escala comun de potencia'); name='02_comparacion';
   case 3
    tiledlayout(2,2); maps={S.phi,G.delta,Q.phiCompSTEP,Q.phiCompIntegrada}; names={'Fase plana','Perturbacion STEP (envuelta)','Compensacion STEP','Patron final integrado'}; for j=1:4, nexttile; imagesc(S.x*1e3,S.x*1e3,angle(exp(1i*maps{j}))); axis image xy; clim([-pi pi]); title(names{j}); colorbar; xlabel('mm'); ylabel('mm'); end; colormap hsv; name='03_fase';
   case 4
    tiledlayout(1,2); nexttile; plot(Q.depths,Q.axial','LineWidth',1.4); xline(2,'--'); grid on; legend(labels,'Location','best'); xlabel('Distancia desde ojo (m)'); ylabel('Similitud'); nexttile; plot(Q.fine,Q.axialFine','LineWidth',1.4); xline(2,'--'); grid on; xlabel('Distancia desde ojo (m)'); ylabel('Similitud'); sgtitle('Barridos axiales recalculados'); name='04_profundidad';
   case 5
    tiledlayout(1,2); nexttile; bar([100*S.capture0 100*S.capture]); xticklabels({'GS','Optimizado'}); ylabel('Captura (%)'); grid on; nexttile; plot(S.history,'LineWidth',1.3); legend('Objetivo','Similitud','Captura fraccional'); xlabel('Iteracion'); grid on; sgtitle('Optimizacion plana de referencia'); name='05_optimizacion';
   case 6
    tiledlayout(1,3); nexttile; surf(G.xg*1e3,G.yg*1e3,G.Hg*1e6,'EdgeColor','none'); xlabel('x mm'); ylabel('y mm'); zlabel('h um'); title('Altura STEP'); nexttile; [gx,gy]=meshgrid(G.xg); H=G.Hessian; hq=.5*(H(1,1)*gx.^2+2*H(1,2)*gx.*gy+H(2,2)*gy.^2); imagesc(G.xg*1e3,G.yg*1e3,(G.Hg-hq)*1e9); axis image xy; colorbar; title('Residuo cuadratico (nm)'); nexttile; bar(G.aberrations.coefficient_waves_RMS); xticks(1:height(G.aberrations)); xticklabels(string(G.aberrations.mode)); xtickangle(45); ylabel('Ondas RMS'); title('Modos QR'); name='06_geometria_STEP';
   case {7,8,9}
    geometry(gca,G,S,Q,cadFile,xx,yy,I,fnum); names={'07_isometrica','08_lateral','09_conductor'}; name=names{fnum-6};
   case 10
    barh(stack.Espesor_mm); yticks(1:height(stack)); yticklabels(stack.Material); set(gca,'YDir','reverse'); xlabel('Espesor (mm)'); title('Laminado propuesto: pelicula sustituye parte de PVB (hipotesis)'); grid on; name='10_laminado';
   case 11
    tiledlayout(1,2); nexttile; hold on; K=V.K_m_inv; z=linspace(0,1,400); x=linspace(-.5,.5,400); [a,c]=meshgrid(x,z); imagesc(x,z,cos(K(1)*a*1e-6+K(3)*c*1e-6)); axis image xy; colormap gray; xlabel('x (um)'); ylabel('z (um)'); title('Red central ilustrativa (1 um de profundidad)'); nexttile; axis off; text(.05,.8,sprintf('Periodo: %.3f nm\nInclinacion K: %.3f deg\nEspesor activo: %.1f um\nDelta n: %.3f\nEficiencia s: %.2f %%\nEficiencia p: %.2f %%',V.period_m*1e9,V.slant_deg,V.opts.d*1e6,V.opts.dn,100*V.eta_s,100*V.eta_p),'FontSize',17); title('Kogelnik central, no mapa de franjas local'); name='11_red_volumetrica';
   case 12
    tiledlayout(1,3); nexttile; a=V.angleSweep; plot(a.angle_air_deg,100*[a.eta_s a.eta_p]); xline(rad2deg(S.theta),'--'); xlabel('Incidencia aire (deg)'); ylabel('Eficiencia (%)'); legend('s','p'); grid on; nexttile; a=V.spectralSweep; plot(a.lambda_nm,100*[a.eta_s a.eta_p]); xline(S.lambda*1e9,'--'); xlabel('nm'); grid on; nexttile; a=V.shrinkSweep; plot(a.shrink_pct,100*[a.eta_s a.eta_p]); xlabel('Contraccion residual (%)'); grid on; sgtitle('Selectividad central de Bragg'); name='12_Bragg';
   case 13
    tiledlayout(1,2); nexttile; bar([T.Captura_incidente_pct T.EnergiaUtil_incidente_pct]); xticks(1:5); xticklabels(labels); xtickangle(20); legend('Pupila','Util'); ylabel('Potencia incidente (%)'); grid on; nexttile; barh([100 100*b.factor_interfaces 100*b.factor_vol final.Captura_incidente_pct final.EnergiaUtil_incidente_pct]); yticks(1:5); yticklabels({'Incidente','Interfaces','Interfaces + Bragg','Pupila','ROI'}); set(gca,'YDir','reverse'); xlim([0 105]); xlabel('%'); grid on; name='13_energia';
   case 14
    tiledlayout(1,2); for j=1:2, nexttile; hold on; for L=[.5 2], a=stat(stat.L_mm==L,:); if j==1, errorbar(a.altura_nm,a.sim_mean,a.sim_std,'-o'); ylabel('Similitud'); else, plot(a.altura_nm,a.util_ideal_mean_pct,'-o'); ylabel('Energia util escalar (%)'); end; end; xlabel('Altura RMS (nm)'); legend('L=0.5 mm','L=2 mm'); grid on; end; sgtitle('Sensibilidad previa escalar: tres semillas por condicion'); name='14_sensibilidad';
   case 15
    tiledlayout(2,2); fields={'mallas','iteraciones','semillas'}; axesnames={'N','IterR1','Seed'}; for j=1:3, nexttile; if isfield(conv,fields{j}), a=conv.(fields{j}); yyaxis left; plot(a.(axesnames{j}),a.Score,'-o'); ylabel('Similitud'); yyaxis right; plot(a.(axesnames{j}),a.Capture_pct,'-s'); ylabel('Captura (%)'); xlabel(axesnames{j}); grid on; else, text(.1,.5,'CSV no disponible'); end; end; nexttile; axis off; text(.02,.8,sprintf('HOE integrado nominal\nPico %.3f m\nSimilitud %.6f\nEnergia util %.4f %%\nPadding validado: %d',final.PicoFino_m,final.Similitud,final.EnergiaUtil_incidente_pct,paddingPassed),'FontSize',16); sgtitle('Convergencia de referencia y resultado final'); name='15_resumen_convergencia';
  end
  exportgraphics(f,fullfile(out,[name '.png']),'Resolution',opts.dpi); if opts.saveFig, savefig(f,fullfile(out,[name '.fig'])); end
 catch ME
  warning('Figura %02d no exportada: %s',fnum,ME.message); fid=fopen(fullfile(out,'errores_figuras.txt'),'a'); if fid>0, fprintf(fid,'%02d: %s\n',fnum,ME.message); fclose(fid); end
 end
end
end
function p=resolve(p,root)
p=char(p); if isfile(p), return; end
q=fullfile(root,p); if isfile(q), p=q; return; end
[folder,n,e]=fileparts(p); [~,parent]=fileparts(folder); q=fullfile(root,parent,[n e]); if isfile(q), p=q; return; end
error('Archivo requerido no encontrado: %s',p);
end
function geometry(ax,G,S,Q,cadFile,x,y,I,mode)
% Ejes locales: x horizontal, y arriba, z hacia habitaculo. Vista nominal.
hold(ax,'on'); have=false;
if ~isempty(cadFile)&&isfile(cadFile)
 try
  tr=stlread(cadFile); P=(tr.Points*1e-3-G.center)*G.R'; assert(max(abs(P(:)))<10,'STL debe estar en mm y marco original');
  patch(ax,'Vertices',P,'Faces',tr.ConnectivityList,'FaceColor',[.35 .65 .8],'FaceAlpha',.22,'EdgeColor','none'); have=true;
 catch ME, warning('STL omitido: %s',ME.message); end
end
if ~have, surf(ax,G.xg,G.yg,G.Hg,'FaceColor',[.4 .7 .85],'EdgeColor','none'); end
w=S.W/2; z=-(Q.glass_m+Q.halfFilm_m); patch(ax,[-w w w -w],[-w -w w w],z*ones(1,4),[.1 .7 .3],'FaceAlpha',.9);
E=[0 0 S.eyeDist]; H=[0 0 z]; entry=[-Q.walkoff_mm*1e-3 0 0]; src=entry+[-.5*sin(S.theta) 0 .5*cos(S.theta)];
plot3(ax,[src(1) entry(1) H(1)],[src(2) entry(2) H(2)],[src(3) entry(3) H(3)],'Color',[.9 .5 .1],'LineWidth',2);
plot3(ax,[0 E(1)],[0 E(2)],[z E(3)],'b-','LineWidth',2); plot3(ax,[0 0],[0 0],[z -S.D],'b--','LineWidth',1.4);
scatter3(ax,E(1),E(2),E(3),35,'k','filled'); text(ax,E(1),E(2),E(3),' Ojo');
[X,Y]=meshgrid(x,y); RGB=zeros([size(I),3]); RGB(:,:,2)=I/max(I(:)); surface(ax,X,Y,-S.D*ones(size(X)),RGB,'FaceColor','texturemap','EdgeColor','none','AlphaData',min(1,3*I/max(I(:))),'FaceAlpha','texturemap','AlphaDataMapping','none');
axis(ax,'equal'); grid(ax,'on'); xlabel(ax,'x local (m)'); ylabel(ax,'y local (m)'); zlabel(ax,'z local (m)');
if mode==7, view(ax,[-35 22]); title(ax,'Geometria a escala - marco optico local'); elseif mode==8, view(ax,[0 0]); title(ax,'Corte optico x-z (trayectorias centrales esquematicas)'); else, camtarget(ax,[0 0 -S.D]); campos(ax,E); camup(ax,[0 1 0]); camproj(ax,'perspective'); camva(ax,45); title(ax,'Vista geometrica desde el ojo (no simulacion retinal)'); end
if ~have, subtitle(ax,'Sin STL: solo region local STEP'); end
end
