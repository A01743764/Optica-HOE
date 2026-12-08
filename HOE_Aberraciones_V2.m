function HOE_Aberraciones_V2(stepFile,matFile,modo)
% Sensibilidad escalar de pantalla de fase usando CAD STEP nominal validado.
% HOE_Aberraciones_V2; HOE_Aberraciones_V2([],[],'completo')
% No usa STL ni recalcula el holograma. No modela Bragg, refraccion o fabricacion.
root=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(stepFile)
    d=dir(fullfile(root,'validacion_STEP_*','geometria_STEP_validada.mat'));
    assert(~isempty(d),'No se encuentra geometria_STEP_validada.mat.');
    [~,i]=max([d.datenum]); stepFile=fullfile(d(i).folder,d(i).name);
end
if nargin<2 || isempty(matFile)
    candidates={fullfile(root,'resultados_Final_CentroOriginal','datos_HOE.mat'),fullfile(root,'resultados_Final','datos_HOE.mat')};
    ix=find(cellfun(@(p) exist(p,'file')==2,candidates),1);
    assert(~isempty(ix),'Indicar datos_HOE.mat del diseno plano optimizado.');
    matFile=candidates{ix};
end
if nargin<3 || isempty(modo), modo='rapido'; end
assert(any(strcmp(modo,{'rapido','completo'})),'Modo rapido o completo.');
out=fullfile(root,['resultados_Aberraciones_V2_' datestr(now,'yyyymmdd_HHMMSS')]); mkdir(out);
s=load(matFile,'lambda','W','N','dx','D','eyeDist','theta','x','xe','xv','T','Te','phi','pupilRadius','capture','score1');
G=load(stepFile,'lambda','W','N','dx','D','eyeDist','theta','x','pupilRadius','h','delta','Hessian','R','center','curvedValid','nominalOnly','thickness_m','cabinOrientation');
for key={'lambda','W','N','dx','D','eyeDist','theta','pupilRadius','x'}
    name=key{1}; assert(isequal(size(s.(name)),size(G.(name))) && max(abs(s.(name)-G.(name)),[],'all')<1e-12,['Mallas/parametros incompatibles: ' name]);
end
assert(G.curvedValid && G.nominalOnly && all(isfinite(G.h),'all') && all(isfinite(G.delta),'all'),'STEP nominal invalido.');
assert(isequal(size(G.h),[s.N s.N]) && isequal(size(G.delta),[s.N s.N]) && isequal(size(s.phi),[s.N s.N]),'Dimensiones incompatibles.');
assert(norm(G.R*G.R'-eye(3),'fro')<1e-9 && abs(det(G.R)-1)<1e-9,'Marco invalido.');
assert(max(abs(G.delta+2*pi/s.lambda*(1+cos(s.theta))*G.h),[],'all')<1e-8,'Fase STEP inconsistente.');
% Se interpreta phi como diseno abstracto en ejes locales STEP, no como
% patron fisico ya grabado ni rotacion de un holograma manufacturado.
N=s.N; x=s.x; dx=s.dx; k=2*pi/s.lambda; De=s.D+s.eyeDist;
[X,Y]=meshgrid(x); r2=X.^2+Y.^2; A=abs(X)<s.W/2 & abs(Y)<s.W/2;
U=A.*exp(1i*s.phi); power=sum(abs(U(:)).^2); pupil=r2<=s.pupilRadius^2;
idx=find(abs(x)<=s.pupilRadius); M=ceil((N+numel(idx)-1)/128)*128;
dif=(idx(1)-N):(idx(end)-1); sampling=dx*max(abs(dif*dx))/(s.lambda*s.eyeDist);
assert(sampling<.5,'Muestreo P insuficiente.');
kernel=zeros(1,M); kernel(mod(dif,M)+1)=exp(1i*k*(dif*dx).^2/(2*s.eyeDist));
kf=fft(kernel); H=(dx^2/(1i*s.lambda*s.eyeDist))*(kf.'*kf);
C=exp(-1i*k*r2/(2*De)); te=sqrt(max(s.Te,0)); te=te/norm(te(:));
roi=s.Te>.05*max(s.Te(:)); target=s.Te/max(s.Te(:));
% Escala fisica comun: energia por pixel / potencia emitida.
% Todos los casos tienen igual malla y potencia de salida ideal.
rows=cell(0,13); images=struct(); axialCurves=struct(); lastImage=[]; lastAxial=[]; plotx=[]; ploty=[]; metrics=table();
depths=1.4:.05:2.6; delta=G.delta;
fprintf('Fuente fase plana: %s\nFuente geometria STEP: %s\n',matFile,stepFile);
fprintf('MODELO NOMINAL: no certifica tolerancias, materiales ni orientacion de montaje.\n');
[base,~]=evaluate('plano','referencia',zeros(N),U,true,NaN,0);
assert(abs(base{5}/100-s.capture)<1e-7 && abs(base{6}-s.score1)<1e-7,'No se reproduce referencia MAT. Revisar operadores.');
rows(end+1,:)=base; images.plano=lastImage; axialCurves.plano=lastAxial;
% Compensaciones fijas de orden creciente, todas frente al mismo STEP.
phaseFactor=-k*(1+cos(s.theta));
Hq=G.Hessian;
deltaDef=phaseFactor*(trace(Hq)/4)*r2;
deltaQuad=phaseFactor*.5*(Hq(1,1)*X.^2+2*Hq(1,2)*X.*Y+Hq(2,2)*Y.^2);
keys={'curvo_sin_comp','comp_defocus','comp_cuadratica','curvo_comp_ideal'};
% No volver a utilizar phiComp ni h del STL.
for j=1:4
    switch j
        case 1, correction=zeros(N);
        case 2, correction=deltaDef;
        case 3, correction=deltaQuad;
        case 4, correction=delta;
    end
    residualPhase=delta-correction;
    % evaluate aplica el residuo al campo plano (equivalente algebraico).
    [row,~]=evaluate(keys{j},'STEP nominal',residualPhase,U,true,NaN,0);
    rows(end+1,:)=row; images.(keys{j})=lastImage; axialCurves.(keys{j})=lastAxial;
    fprintf('Correccion %s: paso residual %.6g rad\n',keys{j},row{11});
end
phiCompSTEP=angle(exp(1i*(s.phi-delta)));
Uideal=A.*exp(1i*phiCompSTEP).*exp(1i*delta);
res=norm(Uideal-U,'fro')/norm(U,'fro');
assert(res<1e-10,'Fallo cancelacion algebraica nominal.');
assert(abs(rows{end,5}-base{5})<1e-7 && abs(rows{end,6}-base{6})<1e-7,'Fallo referencia compensada.');
fprintf('Residuo cancelacion nominal %.3g (identidad algebraica, no validacion fisica).\n',res);
save(fullfile(out,'fase_compensada_STEP.mat'),'phiCompSTEP','stepFile','matFile','-v7.3');
clear correction residualPhase deltaDef deltaQuad
% Residuo cuadratico y nominal se comparan en malla optica; piston no afecta intensidad.
fprintf('RMS altura residual cuadratica (malla optica) %.6f nm\n',std((delta-phaseFactor*.5*(Hq(1,1)*X.^2+2*Hq(1,2)*X.*Y+Hq(2,2)*Y.^2))/phaseFactor,1,'all')*1e9);
checkpoint();
% Modos sinteticos individuales sobre apertura CUADRADA, no base QR de STEP.
% No son Zernike ortonormales ni mediciones; se aplican tras compensacion ideal.
% Eliminar piston; para modos de orden superior eliminar tambien tilt.
xx=2*X/s.W; yy=2*Y/s.W;
names={'tilt_x','tilt_y','desenfoque','astig_0','astig_45','coma_x','coma_y','esferica'};
if strcmp(modo,'rapido'), amps=[.05 .15 .35]; sigmas=[25 100 250]; seeds=1; else, amps=[.025 .05 .1 .15 .25 .35 .5]; sigmas=[10 25 50 100 250 500 1000]; seeds=1:3; end
for m=1:numel(names)
    switch m
        case 1, g=xx;
        case 2, g=yy;
        case 3, g=xx.^2+yy.^2;
        case 4, g=xx.^2-yy.^2;
        case 5, g=2*xx.*yy;
        case 6, g=xx.*(xx.^2+yy.^2);
        case 7, g=yy.*(xx.^2+yy.^2);
        case 8, g=(xx.^2+yy.^2).^2;
    end
    g=g-mean(g(A));
    if m>=3
        g=g-sum(g(A).*xx(A))/sum(xx(A).^2)*xx;
        g=g-sum(g(A).*yy(A))/sum(yy(A).^2)*yy;
    end
    if m==8 % quitar desenfoque para aislar cuarto orden
        b=xx.^2+yy.^2; b=b-mean(b(A)); g=g-sum(g(A).*b(A))/sum(b(A).^2)*b;
    end
    g=g/sqrt(mean(g(A).^2));
    for a=amps
        [row,~]=evaluate(names{m},'OPD sintetica',2*pi*a*g,Uideal,false,a,0); rows(end+1,:)=row;
        if a==amps(end), images.(names{m})=lastImage; end
    end
    checkpoint();
end
% Error de altura suave, correlacion espacial especificada, no medicion.
% Filtro gaussiano espectral: autocorrelacion aproximada exp(-r^2/(2 ell^2)).
f=(-N/2:N/2-1)/s.W; [FX,FY]=meshgrid(f); ells=[.5 2]*1e-3;
for ell=ells
    filt=exp(-pi^2*ell^2*(FX.^2+FY.^2));
    for seed=seeds
        rng(seed); g=real(ifft2(ifftshift(fftshift(fft2(randn(N))).*filt)));
        g=g-mean(g(A)); g=g/sqrt(mean(g(A).^2));
        for sig=sigmas
            d=-k*(1+cos(s.theta))*sig*1e-9*g;
            % Compensacion nominal fija: error residual de altura.
            [row,~]=evaluate(sprintf('altura_L%.1f_seed%d',ell*1e3,seed),'altura sintetica',d,Uideal,false,NaN,sig); rows(end+1,:)=row;
            if seed==1 && sig==sigmas(end), images.(sprintf('altura_L%d',round(ell*1e4)))=lastImage; end
        end
        checkpoint();
    end
end
checkpoint();
% Barrido axial adicional para tres modos a amplitud intermedia.
% Se reporta para estos casos y los tres nominales; otros quedan NaN.
for m=[3 4 6]
    switch m
        case 3, g=xx.^2+yy.^2;
        case 4, g=xx.^2-yy.^2;
        case 6, g=xx.*(xx.^2+yy.^2);
    end
    g=g-mean(g(A)); g=g-sum(g(A).*xx(A))/sum(xx(A).^2)*xx; g=g-sum(g(A).*yy(A))/sum(yy(A).^2)*yy;
    g=g/sqrt(mean(g(A).^2)); a=amps(ceil(numel(amps)/2));
    [row,~]=evaluate(names{m},'OPD sintetica',2*pi*a*g,Uideal,true,a,0);
    j=find(strcmp(rows(:,1),names{m}) & cell2mat(rows(:,3))==a,1); rows(j,:)=row; axialCurves.(names{m})=lastAxial;
end
checkpoint();
% Figuras comparables: misma ventana fisica y escala de intensidad.
fig=figure('Color','w','Name','Casos nominales'); keys={'plano','curvo_sin_comp','comp_defocus','comp_cuadratica','curvo_comp_ideal'};
for j=1:5
    subplot(2,3,j); imagesc(plotx*1e3,ploty*1e3,images.(keys{j})); axis image xy; caxis([0 max(images.plano(:))]); title(keys{j},'Interpreter','none'); xlabel('mm'); ylabel('mm'); colorbar;
end
colormap gray; saveas(fig,fullfile(out,'A_nominal.png'));
fig=figure('Color','w','Name','Sensibilidad modal');
for j=1:2
    subplot(1,2,j); hold on; grid on;
    for m=1:numel(names)
        mask=strcmp(metrics.Caso,names{m}); if j==1, v=metrics.Captura_pct; else, v=metrics.Similitud; end
        plot(metrics.OPD_RMS_lambda(mask),v(mask),'-o','DisplayName',names{m});
    end
    if j==1, ylabel('Captura (%)'); else, ylabel('Similitud amplitud'); end
    xlabel('OPD RMS / lambda'); legend('Interpreter','none','Location','best');
end
saveas(fig,fullfile(out,'B_modos.png'));
fig=figure('Color','w','Name','Errores de altura');
for j=1:2
    subplot(1,2,j); hold on; grid on;
    for ell=ells
        for seed=seeds
            mask=strcmp(metrics.Caso,sprintf('altura_L%.1f_seed%d',ell*1e3,seed));
            if j==1, v=metrics.Captura_pct; else, v=metrics.Similitud; end
            plot(metrics.Altura_RMS_nm(mask),v(mask),'-o','DisplayName',sprintf('L %.1f mm, seed %d',ell*1e3,seed));
        end
    end
    xlabel('Altura RMS (nm)'); if j==1, ylabel('Captura (%)'); else, ylabel('Similitud amplitud'); end; legend('Location','best');
end
saveas(fig,fullfile(out,'C_altura.png'));
fig=figure('Color','w','Name','Barridos axiales'); hold on; grid on;
keys=fieldnames(axialCurves); for j=1:numel(keys), plot(depths,axialCurves.(keys{j}),'-','DisplayName',keys{j}); end
xlabel('Distancia desde ojo (m)'); ylabel('Similitud amplitud'); legend('Interpreter','none','Location','best'); saveas(fig,fullfile(out,'D_axial.png'));
fig=figure('Color','w','Name','Reconstrucciones aberradas');
for j=1:numel(names)
    subplot(2,4,j); imagesc(plotx*1e3,ploty*1e3,images.(names{j})); axis image xy; caxis([0 max(images.plano(:))]); title(names{j},'Interpreter','none'); xlabel('mm'); ylabel('mm');
end
colormap gray; saveas(fig,fullfile(out,'E_reconstrucciones.png'));
disp(metrics); fprintf('Resultados: %s\n',out);
    function [row,e]=evaluate(name,kind,d,u,scan,opd,sig)
        % d is unwrapped perturbation. Step check only applies to this residual,
        % not to the combined hologram spectrum or physical carrier.
        step=max([max(abs(diff(d,1,1)),[],'all'),max(abs(diff(d,1,2)),[],'all')]);
        rmsPhase=std(d(A),1); lastAxial=nan(size(depths));
        % Common physical plot window: target support + 20 percent margin.
        ixp=find(abs(s.xe)<=1.2*max(abs(s.xe(any(roi,1))))); iyp=find(abs(s.xe)<=1.2*max(abs(s.xe(any(roi,2)))));
        plotx=s.xe(ixp); ploty=s.xe(iyp); lastImage=nan(numel(iyp),numel(ixp)); e=[];
        if step>=pi
            warning('%s: fase perturbadora submuestreada; se omite.',name);
            row={name,kind,opd,sig,NaN,NaN,NaN,NaN,NaN,rmsPhase,step,false,NaN}; return
        end
        fieldHOE=u.*exp(1i*d); pad=zeros(M,'like',fieldHOE); pad(1:N,1:N)=fieldHOE;
        p=ifft2(fft2(pad).*H); e=zeros(N,'like',fieldHOE); e(idx,idx)=p(idx,idx); e=e.*pupil;
        cap=sum(abs(e(:)).^2)/power;
        ampField=abs(fftshift(ifft2(ifftshift(C.*e)))*N); % output chirp has unit modulus
        I=ampField.^2; score=sum(ampField(:).*te(:))/max(norm(ampField(:)),eps);
        frac=sum(I(roi))/max(sum(I(:)),eps); useful=sum(I(roi))/power;
        % Cosine intensity similarity (not SSIM); no toolbox needed.
        intensityScore=sum(I(:).*target(:))/max(norm(I(:))*norm(target(:)),eps);
        lastImage=I(iyp,ixp)/power; peak=NaN;
        if scan
            for iz=1:numel(depths)
                z=depths(iz); xz=(-N/2:N/2-1)*s.lambda*z/s.W;
                [XZ,YZ]=meshgrid(xz); t=sqrt(max(0,interp2(s.xv,s.xv,s.T,XZ,YZ,'linear',0)));
                ampField=abs(fftshift(ifft2(ifftshift(e.*exp(-1i*k*r2/(2*z)))))*N);
                lastAxial(iz)=sum(ampField(:).*t(:))/max(norm(ampField(:))*norm(t(:)),eps);
            end
            [~,peakIndex]=max(lastAxial); peak=depths(peakIndex);
        end
        row={name,kind,opd,sig,100*cap,score,intensityScore,100*frac,100*useful,rmsPhase,step,true,peak};
        fprintf('%s | OPD %.3g lambda | altura %.3g nm | captura %.3f %% | similitud %.4f\n',name,opd,sig,100*cap,score);
    end
    function checkpoint()
        metrics=cell2table(rows,'VariableNames',{'Caso','Tipo','OPD_RMS_lambda','Altura_RMS_nm','Captura_pct','Similitud','SimilitudIntensidad','EnergiaROI_pct','EnergiaUtil_pct','FaseRMS_rad','PasoFase_rad','MuestreoOK','Pico_m'});
        writetable(metrics,fullfile(out,'metricas.csv'));
        save(fullfile(out,'aberraciones.mat'),'metrics','images','axialCurves','depths','matFile','stepFile','modo','res','sampling','plotx','ploty');
    end
end
