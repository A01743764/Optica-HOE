function G = HOE_Validacion_STEP(dataDir,cadFile,N)
% HOE_VALIDACION_STEP  Validacion del CAD nominal de Vitro, sin PDE Toolbox.
% G=HOE_Validacion_STEP; busca la ultima carpeta de extraccion junto al .m.
% G=HOE_Validacion_STEP('ruta/carpeta_o_zip','ruta/parabrisas.stl',2048)
% STL opcional SOLO para dibujar; no participa en ninguna prueba ni fase.
% Convencion: filas de R = e_x,e_y,n; coordenadas locales (p-C)*R'.
% El eje +z apunta al lado concavo, aceptado como habitaculo nominal.
% Todas las magnitudes exportadas en SI salvo campos con sufijo explicito.
% Modelo escalar de pantalla de fase: no valida Bragg, materiales ni fabricacion.
base=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(dataDir)
    d=dir(fullfile(base,'resultados_Extraccion_STEP_*'));
    d=d([d.isdir] | endsWith({d.name},'.zip'));
    assert(~isempty(d),'No se encuentra la carpeta/ZIP de FreeCAD junto al .m.');
    [~,idx]=sort({d.name}); dataDir=fullfile(base,d(idx(end)).name);
end
if nargin<2, cadFile=fullfile(base,'parabrisas.stl'); end
if nargin<3 || isempty(N), N=2048; end
assert(isscalar(N)&&N>=32&&mod(N,2)==0&&N==round(N),'N debe ser entero par >=32.');
dataDir=char(dataDir);
if endsWith(dataDir,'.zip','IgnoreCase',true)
    tmp=tempname; mkdir(tmp); unzip(dataDir,tmp);
    cleanup=onCleanup(@()rmdir(tmp,'s')); %#ok<NASGU>
    d=dir(fullfile(tmp,'resultados_Extraccion_STEP_*','geometria_STEP.json'));
    assert(numel(d)==1,'ZIP ambiguo o sin geometria_STEP.json.');
    dataDir=d(1).folder;
end
out=fullfile(base,['validacion_STEP_' datestr(now,'yyyymmdd_HHMMSS')]); mkdir(out);
J=jsondecode(fileread(fullfile(dataDir,'geometria_STEP.json')));
T=readtable(fullfile(dataDir,'mapa_HOE.csv'));
L=readtable(fullfile(dataDir,'espesores_locales.csv'));
Cen=readtable(fullfile(dataDir,'espesores_centro.csv'));
I=readtable(fullfile(dataDir,'interfaces_locales.csv'));
B=readtable(fullfile(dataDir,'capas_globales.csv'));
Q=readtable(fullfile(dataDir,'curvatura_diferencial.csv'));
R=J.R_rows; center=J.center_mm(:)'*1e-3; ng=J.grid_N;
lambda=532e-9; theta=pi/6; W=.020; D=1.4; eyeDist=.6; pupilRadius=.0025;
k=2*pi/lambda; phaseFactor=-k*(1+cos(theta));
assert(isequal(size(R),[3 3])&&norm(R*R'-eye(3),'fro')<1e-9&&abs(det(R)-1)<1e-9,'Marco no ortonormal/dextrogiro.');
assert(mod(ng,2)==1&&ng>=9&&height(T)==ng^2,'Malla incompleta.');
assert(all(T.valid==1)&&J.coverage==1&&isempty(J.errors),'Extraccion con puntos invalidos.');
assert(all(T.i>=0&T.i<ng&T.j>=0&T.j<ng&T.i==round(T.i)&T.j==round(T.j)),'Indices invalidos.');
ix=sub2ind([ng ng],T.j+1,T.i+1); assert(numel(unique(ix))==ng^2,'Indices duplicados.');
map=@(v) reshape(accumarray(ix,v,[ng^2 1]),ng,ng);
Xg=map(T.x_mm)*1e-3; Yg=map(T.y_mm)*1e-3; Hg=map(T.h_mm)*1e-3;
xg=Xg(1,:); yg=Yg(:,1)'; ds=J.grid_step_mm*1e-3;
assert(max(abs(diff(xg)-ds))<1e-12&&max(abs(diff(yg)-ds))<1e-12,'Paso no uniforme.');
assert(max(abs([xg([1 end]) yg([1 end])]-[-W/2 W/2 -W/2 W/2]))<1e-10,'Apertura incorrecta.');
assert(max(abs(Xg-repmat(xg,ng,1)),[],'all')<1e-12&&max(abs(Yg-repmat(yg',1,ng)),[],'all')<1e-12,'Coordenadas inconsistentes.');
P=[T.X_mm T.Y_mm T.Z_mm]*1e-3; local=(P-center)*R';
V=[T.nx T.ny T.nz]; Vl=[T.n_local_x T.n_local_y T.n_local_z];
assert(all(isfinite([P V Vl local]),'all')&&all(isfinite(Hg),'all'),'Valores no finitos.');
coordErr=max(vecnorm(local-[T.x_mm T.y_mm T.h_mm]*1e-3,2,2));
normalErr=max(abs(vecnorm(V,2,2)-1)); normalFrameErr=max(vecnorm(V*R'-Vl,2,2));
assert(coordErr<5e-7&&normalErr<1e-8&&normalFrameErr<1e-8&&all(Vl(:,3)>0),'Error de coordenadas/normales.');
c=(ng+1)/2; assert(abs(Hg(c,c))<5e-7,'Centro no coincide con plano tangente.');
[hx,hy]=gradient(Hg,ds,ds); nv=[-hx(:),-hy(:),ones(ng^2,1)]; nv=nv./vecnorm(nv,2,2);
Vgrid=[reshape(map(Vl(:,1)),[],1),reshape(map(Vl(:,2)),[],1),reshape(map(Vl(:,3)),[],1)];
a=acosd(max(-1,min(1,sum(nv.*Vgrid,2)))); a=reshape(a,ng,ng); normalSlopeMax=max(a(2:end-1,2:end-1),[],'all');
assert(normalSlopeMax<.01,'Normales incompatibles con gradiente de altura.');
assert(J.layer_order_checks&&all(L.hits==2)&&all(L.thickness_mm>0),'Espesores invalidos.');
valid=strcmpi(string(I.valid),'true')|strcmp(string(I.valid),'1');
assert(all(valid)&&all(string(I.order)=="COMPOUND036;COMPOUND037;COMPOUND038"),'Orden de capas invalido.');
assert(max(abs([I.gap_1_mm;I.gap_2_mm]))<=J.interface_tolerance_mm,'Interfaces fuera de tolerancia de extraccion.');
labels=["COMPOUND036";"COMPOUND037";"COMPOUND038"]; thickness=zeros(3,1); thicknessRange=zeros(3,2);
for j=1:3
    sel=string(Cen.component)==labels(j); assert(nnz(sel)==1,'Capa central ausente.');
    thickness(j)=Cen.thickness_mm(sel)*1e-3;
    z=L.thickness_mm(string(L.component)==labels(j))*1e-3; assert(~isempty(z),'Capa local ausente.'); thicknessRange(j,:)=[min(z) max(z)];
end
assert(max(Cen.t_max_mm)<J.interface_tolerance_mm&&abs(max(Cen.t_max_mm))<J.reprojection_tolerance_mm,'Capas no quedan detras de +z.');
[~,j]=min(Q.step_mm); H=[Q.kxx_m_inv(j),Q.kxy_m_inv(j);Q.kxy_m_inv(j),Q.kyy_m_inv(j)];
[dirs,e]=eig(H); kval=diag(e); radius=1./abs(kval); api=sort(abs(J.k_api_m_inv(:)));
curvErr=max(abs(sort(abs(kval))-api)); assert(curvErr<1e-4,'Hessiana y API no concuerdan.');
Hquad=.5*(H(1,1)*Xg.^2+2*H(1,2)*Xg.*Yg+H(2,2)*Yg.^2); residual=Hg-Hquad;
% Validacion anidada: nodos omitidos de la malla fina (NO verdad experimental).
methods={'linear','cubic','spline'}; coarse=1:2:ng; mask=true(ng); mask(coarse,coarse)=false;
mid=false(ng); mid(2:2:end-1,2:2:end-1)=true;
rmsv=@(v)sqrt(mean(v(:).^2)); err=zeros(3,4);
for j=1:3
    pred=interp2(xg(coarse),yg(coarse),Hg(coarse,coarse),Xg,Yg,methods{j});
    r=pred-Hg; err(j,:)=[rmsv(r(mask))*1e9,max(abs(r(mask)))*1e9,rmsv(r(mid))*1e9,rmsv(r(mask))*abs(phaseFactor)];
end
assert(abs(err(1,3)-J.interpolation_rms_nm)<.02,'Prueba bilineal no reproduce FreeCAD.');
[~,j]=min(err(:,1)); method=methods{j};
interpolation=table(string(methods(:)),err(:,1),err(:,2),err(:,3),err(:,4),'VariableNames',{'method','rms_nm','max_nm','midpoint_rms_nm','phase_rms_rad'});
assert(err(j,4)<.1,'Error de fase en validacion anidada >0.1 rad (criterio propuesto).');
% Malla FFT identica al HOE original: extremo positivo excluido.
dx=W/N; x=(-N/2:N/2-1)*dx; [X,Y]=meshgrid(x);
h=interp2(xg,yg,Hg,X,Y,method); assert(all(isfinite(h),'all'),'Remuestreo invalido.');
delta=phaseFactor*h; phaseStep=max([max(abs(diff(delta,1,1)),[],'all'),max(abs(diff(delta,1,2)),[],'all')]);
assert(phaseStep<pi,'Fase geometrica submuestreada.');
% Modos polinomicos ortonormales discretos sobre cuadrado (NO Zernike circular).
% Ajuste en la malla CAD; QR evita correlacion piston/desenfoque/esferica.
u=Xg(:)/(W/2); v=Yg(:)/(W/2); rr=u.^2+v.^2;
A=[ones(size(u)),u,v,rr,u.^2-v.^2,2*u.*v,u.*rr,v.*rr,rr.^2,u.^3-3*u.*v.^2,3*u.^2.*v-v.^3];
modeNames=["piston";"tilt_x";"tilt_y";"defocus";"astig_0";"astig_45";"coma_x";"coma_y";"spherical";"trefoil_x";"trefoil_y"];
[U,S]=qr(A,0); sg=sign(diag(S)); U=U.*sg'; S=sg.*S;
coeff=U'*(Hg(:)*phaseFactor)/sqrt(numel(Hg)); fit=U*(coeff*sqrt(numel(Hg))); modeResidual=rmsv(Hg(:)*phaseFactor-fit);
aberrations=table(modeNames,coeff,coeff/(2*pi),'VariableNames',{'mode','coefficient_rad_RMS','coefficient_waves_RMS'});
G=struct('lambda',lambda,'theta',theta,'W',W,'N',N,'dx',dx,'x',x,'D',D,'eyeDist',eyeDist,'pupilRadius',pupilRadius,'R',R,'center',center,'h',h,'delta',delta,'phaseStep',phaseStep,'curvedValid',phaseStep<pi,'Hessian',H,'principalRadius_m',radius,'principalDirections_local',dirs,'xg',xg,'yg',yg,'Hg',Hg,'interpolationMethod',method,'interpolation',interpolation,'thickness_m',thickness,'thicknessRange_m',thicknessRange,'layerLabels',labels,'metadata',J,'aberrations',aberrations,'modeTransform',S,'modeResidual_rad',modeResidual,'normalSlopeMax_deg',normalSlopeMax,'coordinateError_m',coordErr,'normalFrameError',normalFrameErr,'quadraticResidualRMS_m',rmsv(residual),'nominalOnly',true,'cabinOrientation','accepted nominal; not independently verified by vehicle assembly');
G.normalsCAD=cat(3,map(Vl(:,1)),map(Vl(:,2)),map(Vl(:,3))); G.layerGlobal=B; G.layerLocal=L; G.interfaces=I;
G.centerThicknessSpan_m=I.total_span_mm(string(I.point)=="center")*1e-3;
G.indexAssumptions=struct('glass532',1.5261,'interlayer',1.48,'confirmed',false); % referencia, no medido
save(fullfile(out,'geometria_STEP_validada.mat'),'-struct','G','-v7.3');
writetable(interpolation,fullfile(out,'interpolacion.csv')); writetable(aberrations,fullfile(out,'aberraciones_geometricas.csv'));
fprintf('\n=== VALIDACION STEP NOMINAL ===\n'); fprintf('Centro m: %.9f %.9f %.9f\n',center); fprintf('det(R) %.12f | error coordenadas %.4g nm\n',det(R),coordErr*1e9);
fprintf('Error angular normales vs gradiente %.6g grados\n',normalSlopeMax); fprintf('Radios principales m: %.6f %.6f\n',sort(radius)); fprintf('Espesores exterior/interlamina/interior mm: %.6f %.6f %.6f\n',thickness*1e3); disp(interpolation);
fprintf('Interpolador: %s | fase max paso %.6f rad\n',method,phaseStep); fprintf('Residuo cuadratico %.6f nm RMS | residuo modal %.6g rad RMS\n',rmsv(residual)*1e9,modeResidual); disp(aberrations);
fprintf('VALIDACION NUMERICA NOMINAL SUPERADA. No certifica tolerancias opticas ni materiales.\nResultados: %s\n',out);
% Figuras separadas de los calculos, guardadas incluso sin STL.
f=figure('Color','w','Name','STEP: geometria y fase'); tiledlayout(2,3,'TileSpacing','compact');
nexttile; imagesc(xg*1e3,yg*1e3,Hg*1e6); axis image xy; colorbar; title('Altura STEP [um]'); xlabel('x [mm]'); ylabel('y [mm]');
nexttile; imagesc(xg*1e3,yg*1e3,Hquad*1e6); axis image xy; colorbar; title('Hessiana [um]');
nexttile; imagesc(xg*1e3,yg*1e3,residual*1e9); axis image xy; colorbar; title('STEP - cuadratico [nm]');
nexttile; imagesc(xg*1e3,yg*1e3,Hg*phaseFactor); axis image xy; colorbar; title('Fase nominal [rad]');
nexttile; imagesc(xg*1e3,yg*1e3,angle(exp(1i*Hg*phaseFactor))); axis image xy; colorbar; title('Fase envuelta [rad]');
nexttile; bar(coeff/(2*pi)); xticks(1:numel(coeff)); xticklabels(modeNames); xtickangle(45); ylabel('Ondas RMS'); title('Modos cuadrados QR'); grid on;
exportgraphics(f,fullfile(out,'geometria_fase.png'),'Resolution',200);
f=figure('Color','w','Name','STEP: sistema optico'); tiledlayout(1,3,'TileSpacing','compact');
% La base local tiene x casi paralelo al ancho CAD Y e y con componente +Z.
% Vista frontal desde +z, y arriba; sin alterar R ni fase.
meshOK=false; if ~isempty(cadFile)&&isfile(cadFile)
    try, tr=stlread(cadFile); pv=(tr.Points*1e-3-center)*R'; faces=tr.ConnectivityList; meshOK=true;
    catch ME, warning('STL grafico omitido: %s',ME.message); end
end
for j=1:3
    ax=nexttile; hold(ax,'on'); grid(ax,'on'); axis(ax,'equal');
    if meshOK, patch(ax,'Vertices',pv,'Faces',faces,'FaceColor',[.55 .75 .88],'EdgeColor','none','FaceAlpha',.25); end
    surf(ax,Xg,Yg,Hg,'EdgeColor','none','FaceColor',[.1 .65 .35]);
    plot3(ax,0,0,0,'ko','MarkerFaceColor','k'); quiver3(ax,0,0,0,0,0,.25,0,'Color',[0 .6 .2],'LineWidth',2);
    if j~=1
        plot3(ax,0,0,eyeDist,'go','MarkerFaceColor','g'); text(ax,0,0,eyeDist,' Ojo nominal');
        plot3(ax,0,0,-D,'bo'); text(ax,0,0,-D,' Imagen virtual');
        plot3(ax,-.5*sin(theta),0,.5*cos(theta),'ro'); text(ax,-.5*sin(theta),0,.5*cos(theta),' Iluminador nominal');
        plot3(ax,[0 0],[0 0],[-D eyeDist],'k:');
    end
    xlabel(ax,'x local [m]'); ylabel(ax,'y local [m]'); zlabel(ax,'z local [m]');
    if j==1, view(ax,0,90); camup(ax,[0 1 0]); title(ax,'Frontal desde habitaculo');
    elseif j==2, view(ax,90,0); title(ax,'Lateral'); else, view(ax,35,25); title(ax,'Isometrica'); end
end
if ~meshOK, sgtitle('Apertura STEP local (sin malla grafica del parabrisas completo)'); else, sgtitle('STL solo visual; geometria optica del STEP'); end
exportgraphics(f,fullfile(out,'orientacion.png'),'Resolution',200);
end
