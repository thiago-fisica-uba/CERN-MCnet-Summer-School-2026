BEGIN PLOT /TC_ZJETS/mass_ll
XLabel=$m_{\ell\ell}$ [GeV]
YLabel=$\mathrm{d}\sigma/\mathrm{d}m_{\ell\ell}$ [pb/GeV]
LogY=0
END PLOT

BEGIN PLOT /TC_ZJETS/n_jets
XLabel=Jets with $p_\mathrm{T} > 10$ GeV
YLabel=$\mathrm{d}\sigma/\mathrm{d}N_\mathrm{jet}$ [pb]
LogY=1
END PLOT

BEGIN PLOT /TC_ZJETS/n_bjets
XLabel=$b$-jets with $p_\mathrm{T} > 10$ GeV
YLabel=$\mathrm{d}\sigma/\mathrm{d}N_b$ [pb]
LogY=1
END PLOT

BEGIN PLOT /TC_ZJETS/ht
XLabel=$H_\mathrm{T}$ [GeV]
YLabel=$\mathrm{d}\sigma/\mathrm{d}H_\mathrm{T}$ [pb/GeV]
LogY=1
END PLOT

BEGIN PLOT /TC_ZJETS/leading_jet_pt
XLabel=Leading jet $p_\mathrm{T}$ [GeV]
YLabel=$\mathrm{d}\sigma/\mathrm{d}p_\mathrm{T}$ [pb/GeV]
LogY=1
END PLOT

