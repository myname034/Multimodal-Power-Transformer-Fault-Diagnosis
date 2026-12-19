function cfg = risk_config()
cfg.imageSize = 64;
cfg.patchSize = 16;
cfg.dModel = 32;
cfg.dgaLength = 24;
cfg.visualTokens = (cfg.imageSize/cfg.patchSize)^2;
cfg.fusedLength = cfg.dgaLength + 2*cfg.visualTokens;
cfg.swinHeads = 2;
cfg.swinWindow = 2;
cfg.swinShift = 1;
cfg.swinFF = 128;

cfg.crossMode = 'bidir';
cfg.crossHeads = 2;
cfg.modalityMode = 'full';

cfg.dgaEncoder = 'SymmetricMultiScaleDGA';
cfg.dgaKernelWidths = [3 5 7];
cfg.dgaFiltersPerGasPerWidth = 2;
cfg.dgaCref = 1.0;
cfg.dgaEpsilon = 1e-5;


cfg.tcnDilations = [1 2 4];
end
