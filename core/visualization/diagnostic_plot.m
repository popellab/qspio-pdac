% SimBiology Diagnostic Plot Generator
%
% Plots SimBiology Data
%
% Inputs: simData - SimBiology output data
%         model   - SimBiology model object


function diagnostic_plot(simData, model)

numClones = howManyClones(simData);
numMHC    = howManyMHC(simData);

f = figure;
% % Set the window in a specific size
% set(f0100,'Position', [50 50 1300 800]);
% Maximized window
set(f,'units','normalized','outerposition',[0 0 1 1])

%% Tumor growth and antigens
subplot(5,5,1); hold on; box on;
simbio_plot(simData,'C1');
simbio_plot(simData,'C2');
simbio_plot(simData,'K');
xlabel('Time (days)'); ylabel('Number of Cancer Cells'); set(gca, 'YScale', 'log'); legend('C1', 'C2','Cmax'); ylim([1 1e14]);

subplot(5,5,2); hold on; box on;
yyaxis left
simbio_plot(simData,'V_T');
xlabel('Time (days)'); ylabel('Tumour Volume'); set(gca, 'YScale', 'log'); %ylim([1 1e12]);
yyaxis right
[~,V_T,~] = selectbyname(simData, 'V_T');
D_T = 2 *(3/(4*pi)*V_T).^(1/3); % in cm after division by 10
plot(simData.time, D_T)
ylabel('Tumour Size (cm)');

subplot(5,5,3); hold on; box on;
for i =0:numClones
simbio_plot(simData,[ 'P',num2str(i)],'CompartmentName','V_T','LegendEntry',['P',num2str(i)]);
end
xlabel('Time (days)'); ylabel('Protein Concentration (M)'); legend; set(gca, 'YScale', 'log'); %ylim([1 1e12]);

%% Antigen presentation
subplot(5,10,7); hold on; box on;
for i =0:numClones
simbio_plot(simData,['P',num2str(i)],'CompartmentName','V_e','LegendEntry',['$P_',num2str(i) '$']);
end
xlabel('Time (days)'); ylabel(''); title('P in endo (M)'); legend; set(gca, 'YScale', 'log'); %ylim([1 1e12]);

subplot(5,10,8); hold on; box on;
for i =0:numClones
simbio_plot(simData,['p',num2str(i)],'CompartmentName','V_e','LegendEntry',['$p_',num2str(i) '$']);
end
xlabel('Time (days)'); ylabel(''); title('p in endo (M)'); legend; set(gca, 'YScale', 'log'); %ylim([1 1e12]);

subplot(5,10,9); hold on; box on;
A_APC = sbioselect(model,'name','A_APC');
A_e = sbioselect(model,'name','A_e');
for j =1:numMHC
for i =0:numClones
simbio_plot(simData,['M',num2str(j),'p',num2str(i)],'CompartmentName','A_e','LegendEntry',['$M_',num2str(j),'-P_',num2str(i) '$'],'surfaceArea',num2str(A_e.Capacity));
end
simbio_plot(simData,['M',num2str(j)],'CompartmentName','A_e','LegendEntry',['$M',num2str(j),'$'],'surfaceArea',num2str(A_e.Capacity));
end
xlabel('Time (days)'); ylabel(''); title('Mp on endo (\#)'); legend; set(gca, 'YScale', 'log'); %ylim([1 1e12]);

subplot(5,10,10); hold on; box on;
for j =1:numMHC
for i =0:numClones
simbio_plot(simData,['M',num2str(j),'p',num2str(i)],'CompartmentName','A_s','LegendEntry',['$M_',num2str(j),'-P_',num2str(i) '$'],'surfaceArea',num2str(A_APC.value));
end
simbio_plot(simData,['M',num2str(j)],'CompartmentName','A_s','LegendEntry',['$M',num2str(j),'$'],'surfaceArea',num2str(A_APC.value));
end
xlabel('Time (days)'); ylabel(''); title('Mp on surf (\#)'); legend; set(gca, 'YScale', 'log'); %ylim([1 1e12]);

%% Teff in LN, Central, Tumor, and Peripheral
subplot(5,5,6); hold on; box on;
for i =0:numClones
simbio_plot(simData,['T',num2str(i)],'CompartmentName','V_LN','LegendEntry',['$T_{',num2str(i),',eff,LN}$']);
end
xlabel('Time (days)'); ylabel('Number of Cells'); legend; set(gca, 'YScale', 'log'); %ylim([1 1e12]);

subplot(5,5,7); hold on; box on;
for i =0:numClones
simbio_plot(simData,['T',num2str(i)],'CompartmentName','V_C','LegendEntry',['$T_{',num2str(i),',eff,C}$']);
end
xlabel('Time (days)'); ylabel('Number of Cells'); legend; set(gca, 'YScale', 'log'); %ylim([1 1e12]);

subplot(5,5,8); hold on; box on;
for i =0:numClones
simbio_plot(simData,['T',num2str(i)],'CompartmentName','V_T','LegendEntry',['$T_{',num2str(i),',eff,T}$']);
end
simbio_plot(simData,['T1_exh'],'CompartmentName','V_T','LegendEntry',['$T1_exh$']);
simbio_plot(simData,['Th_exh'],'CompartmentName','V_T','LegendEntry',['$Th_exh$']);
simbio_plot(simData,['Th'],'CompartmentName','V_T','LegendEntry',['$Th$']);
xlabel('Time (days)'); ylabel('Number of Cells'); legend; set(gca, 'YScale', 'log'); %ylim([1 1e12]);

subplot(5,5,9); hold on; box on;
for i =0:numClones
simbio_plot(simData,['T',num2str(i)],'CompartmentName','V_P','LegendEntry',['$T_{',num2str(i),',eff,P}$']);
end
xlabel('Time (days)'); ylabel('Number of Cells'); legend; set(gca, 'YScale', 'log'); %ylim([1 1e12]);

%% Treg in LN, Central, Tumor, and Peripheral
subplot(5,5,10); hold on; box on;
simbio_plot(simData,'T0','CompartmentName','V_T' ,'LegendEntry','$T_{reg,T}$' );
simbio_plot(simData,'T0','CompartmentName','V_C' ,'LegendEntry','$T_{reg,C}$' );
simbio_plot(simData,'T0','CompartmentName','V_LN','LegendEntry','$T_{reg,LN}$');
simbio_plot(simData,'T0','CompartmentName','V_P','LegendEntry','$T_{reg,P}$');
xlabel('Time (days)'); ylabel('Number of Cells'); legend; set(gca, 'YScale', 'log'); %ylim([1 1e12]);

%% IL2 and Number of generations
subplot(5,10,21); hold on; box on;
simbio_plot(simData,'IL2','CompartmentName','V_LN' ,'LegendEntry','$IL2 in LN$' );
xlabel('Time (days)'); ylabel('IL2 Concentration'); set(gca, 'YScale', 'log');
subplot(5,10,22); hold on; box on;
simbio_plot(simData,'N_aT');
xlabel('Time (days)'); ylabel('');title('Number of gen');

%% Antigen Presenting Cells
subplot(5,5,12); hold on; box on;
simbio_plot(simData,'APC' ,'CompartmentName','V_T' ,'LegendEntry','$APC_{T}$'  );
simbio_plot(simData,'mAPC','CompartmentName','V_T' ,'LegendEntry','$mAPC_{T}$' );
simbio_plot(simData,'APC' ,'CompartmentName','V_LN','LegendEntry','$APC_{LN}$' );
simbio_plot(simData,'mAPC','CompartmentName','V_LN','LegendEntry','$mAPC_{LN}$');
xlabel('Time (days)'); ylabel(''); title('Number of Cells'); legend; set(gca, 'YScale', 'log');

%% Checkpoints and drugs
subplot(5,5,13); hold on; box on;
simbio_plot(simData,'aPD1','CompartmentName','V_C','LegendEntry','aPD1' );
simbio_plot(simData,'aPDL1','CompartmentName','V_C','LegendEntry','aPDL1');
simbio_plot(simData,'aCTLA4','CompartmentName','V_C','LegendEntry','aCTLA4');
simbio_plot(simData,'cabozantinib','CompartmentName','V_C','LegendEntry','cabozantinib');
xlabel('Time (days)'); ylabel('Concentration (M)');legend;


A_syn = sbioselect(model,'name','A_syn');
subplot(5,5,14); hold on; box on;
simbio_plot(simData,'PD1_PDL1','CompartmentName','syn_T_C1' ,'LegendEntry','[PD1-PDL1]' ,'surfaceArea',num2str(A_syn.Value));
simbio_plot(simData,'PD1_PDL2','CompartmentName','syn_T_C1' ,'LegendEntry','[PD1-PDL2]' ,'surfaceArea',num2str(A_syn.Value));
simbio_plot(simData,'PD1_aPD1','CompartmentName','syn_T_C1' ,'LegendEntry','[PD1-aPD1]' ,'surfaceArea',num2str(A_syn.Value));
%simbio_plot(simData,'PDL1_aPDL1','CompartmentName','syn_T_C1','LegendEntry','[PDL1-aPDL1]','surfaceArea',num2str(A_syn.Value));
xlabel('Time (days)'); ylabel('Molecules in synapse'); legend; set(gca, 'YScale', 'log');

subplot(5,5,15); hold on; box on;
simbio_plot(simData,'CD28_CD80','CompartmentName','syn_T_C1' ,'LegendEntry','[CD28-CD80]' ,'surfaceArea',num2str(A_syn.Value));
simbio_plot(simData,'CD28_CD86','CompartmentName','syn_T_C1' ,'LegendEntry','[CD28-CD86]' ,'surfaceArea',num2str(A_syn.Value));
simbio_plot(simData,'CD80_CTLA4','CompartmentName','syn_T_C1' ,'LegendEntry','[CTLA4-CD80]' ,'surfaceArea',num2str(A_syn.Value));
simbio_plot(simData,'CD86_CTLA4','CompartmentName','syn_T_C1' ,'LegendEntry','[CTLA4-CD86]' ,'surfaceArea',num2str(A_syn.Value));
simbio_plot(simData,'PDL1_CD80','CompartmentName','syn_T_C1' ,'LegendEntry','[CD80-PDL1]' ,'surfaceArea',num2str(A_syn.Value));
simbio_plot(simData,'CTLA4_aCTLA4','CompartmentName','syn_T_C1' ,'LegendEntry','[CTLA4-aCTLA4]' ,'surfaceArea',num2str(A_syn.Value));
xlabel('Time (days)'); ylabel('Molecules in synapse'); legend; set(gca, 'YScale', 'log');

%%
subplot(5,5,16); hold on; box on;
simbio_plot(simData,'Fib' ,'CompartmentName','V_T' ,'LegendEntry','$Fib_{T}$'  );
simbio_plot(simData,'CAF' ,'CompartmentName','V_T' ,'LegendEntry','$CAF_{T}$'  );
xlabel('Time (days)'); ylabel('Number of Fibroblasts'); legend;

subplot(5,5,17); hold on; box on;
[~,V_T,~] = selectbyname(simData, 'V_T');
[~,Fib,~] = selectbyname(simData, 'V_T.Fib');
[~,CAF,~] = selectbyname(simData, 'V_T.CAF');
plot(simData.time, Fib./ V_T/1e3);
plot(simData.time, CAF./ V_T/1e3);
xlabel('Time (days)'); ylabel('$fibroblast density (1/mm3)$'); legend('Fib', 'CAFs');

subplot(5,5,18); hold on; box on;
[~,V_T,~] = selectbyname(simData, 'V_T');
[~,Fib,~] = selectbyname(simData, 'V_T.Fib');
[~,CAF,~] = selectbyname(simData, 'V_T.CAF');
[~,ECM,~] = selectbyname(simData, 'V_T.ECM');
% ECM * 1e-9 M/nanomolarity * MW(3e5 g/mole) * VT / (2g/cm^3) * 1000cm^3/L 
ECM_volume_fraction = ECM*1e-9*3e5./1.2 ./ V_T;
Fibroblast_volume_fraction = (Fib*1.6e-9 + CAF*2.4e-9) ./ V_T;
fibrotic_tissue_fraction = (ECM*1e-9*3e5./1.2+Fib*1.6e-9 + CAF*2.4e-9) ./ V_T;
plot(simData.time, Fibroblast_volume_fraction);
plot(simData.time, ECM_volume_fraction);
plot(simData.time, fibrotic_tissue_fraction);
xlabel('Time (days)'); ylabel('fibrotic tissue fraction'); legend('Fibroblasts', 'ECM', 'Total');

subplot(5,5,19); hold on; box on;
[~,ECM_level,~] = selectbyname(simData, 'ECM_level');
%simbio_plot(simData,'ECM' ,'CompartmentName','V_T' ,'LegendEntry','$ECM_{T}$'  );
plot(simData.time,ECM_level);
xlabel('Time (days)'); ylabel('ECM concentration (nM)');

subplot(5,5,20); hold on; box on;
simbio_plot(simData,'Mac_M1' ,'CompartmentName','V_T' ,'LegendEntry','$Mac_M1_{T}$'  );
simbio_plot(simData,'Mac_M2' ,'CompartmentName','V_T' ,'LegendEntry','$Mac_M2_{T}$'  );
simbio_plot(simData,'MDSC' ,'CompartmentName','V_T' ,'LegendEntry','MDSC'  );
xlabel('Time (days)'); ylabel('Number of Macrophages'); legend;

subplot(5,5,21); hold on; box on;
[~,V_T,~] = selectbyname(simData, 'V_T');
[~,Mac_M1,~] = selectbyname(simData, 'V_T.Mac_M1');
[~,Mac_M2,~] = selectbyname(simData, 'V_T.Mac_M2');
[~,MDSC,~] = selectbyname(simData, 'V_T.MDSC');
plot(simData.time, (Mac_M1 + Mac_M2) ./ V_T /1e3);
plot(simData.time, MDSC ./ V_T /1e3);
xlabel('Time (days)'); ylabel('$Macrophage Density (cell/mm^3)$'); legend;

subplot(5,5,22); hold on; box on;
[~,Mac_M1,~] = selectbyname(simData, 'V_T.Mac_M1');
[~,Mac_M2,~] = selectbyname(simData, 'V_T.Mac_M2');
[~,MDSC,~] = selectbyname(simData, 'V_T.MDSC');
plot(simData.time, (Mac_M1 + Mac_M2) ./ MDSC);
%plot(simData.time, CCL2);
xlabel('Time (days)'); ylabel('ratio'); %legend('PDGF', 'CCL2');

