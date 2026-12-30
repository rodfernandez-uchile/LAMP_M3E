function S=mk(rows,wt)
 % rows: 9x10 like mixData0 ; wt weights
 global P mixData0
 S=struct(); d=mixData0; if nargin>0 && ~isempty(rows), for k=1:size(rows,1), d(rows(k,1),2:end)=rows(k,2:end); end, end
 if nargin<2, w=mixData0(:,1); else w=wt(:); end
 S.data=d; S.minFrac=w/sum(w); S.sizeNm=d(:,2); S.domFrac=d(:,3:9)./sum(d(:,3:9),2);
 S.sizeSpreadPct=35*ones(9,1); S.boundarySpreadPct=20*ones(9,1); S.tempC_ref=20; S.Tobs_s_ref=100; S.Tobs_thermal_s=3000; S.Tobs_geol_s=1e5*3.156e7;
 S.goethiteAlteration=true; S.orientationFactor=1; S.shapeAnis=zeros(9,1); S.shapeHcMult=ones(9,1); S.shapeArmMult=ones(9,1);
 S.bias_uT=50; S.armPeak_mT=100; S.density_gcm3=[P.density_gcm3]'; S.rhoMix_kgm3=1000*sum(S.minFrac.*S.density_gcm3);
 S.massPct=100*S.minFrac.*S.density_gcm3/sum(S.minFrac.*S.density_gcm3); S.abundanceBasis='x'; S.isMagneticBasis=false; S.magConcKnown=true;
 S.domainPct=100*(S.minFrac'*S.domFrac)';
 S.Birm_mT=[1 2 5 10 20 30 50 70 100 150 200 300 500 700 1000 1500 2000 2700]'; S.Bback_mT=-[0 5 10 20 30 50 70 100 150 200 300 500 700 1000 1500 2000 2700]';
 [S.BhalfDom,S.DPDom,S.dEffNm]=componentCoercivity(S); if exist("stableRemanenceFraction"), S.stableFrac=stableRemanenceFraction(S); end
end
