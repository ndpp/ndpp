.. _methods_chi:

================
Fission Spectra
================

For a fissionable nuclide, NDPP computes the energy spectra of the fission
neutrons integrated over each outgoing group, as functions of the incoming
energy: the prompt spectrum, the spectrum of each delayed neutron precursor
group, and the total spectrum of all fission neutrons. These are the
:math:`\chi_g(E)` that a multi-group calculation needs, at every incoming
energy rather than averaged over a flux.

-------------
Definitions
-------------

NDPP uses every fission reaction of the library: the total fission reaction
(MT 18) and, where the library has them, the partial reactions (first-,
second-, third- and fourth-chance fission, MT 19, 20, 21 and 38). A reaction
without neutron products, such as an MT 18 that only sums its partial
reactions, contributes nothing. Each fission reaction :math:`r` has a prompt neutron product, with yield :math:`\nu_{p,r}(E)` and
outgoing energy distribution :math:`\chi_{p,r}(E \rightarrow E')`, and may
have delayed neutron products, one per precursor group :math:`d`, with
yields :math:`\nu_{d,r}(E)` and spectra :math:`\chi_{d,r}(E \rightarrow
E')`. (When a library gives only the total neutron yield, the total yield
and its spectrum take the place of the prompt ones.) NDPP computes

.. math::
    :label: chi-prompt

    \chi_{p,g}(E) = \frac{\displaystyle \sum_r \sigma_r(E) \nu_{p,r}(E)
    \int_{E_{g-1}}^{E_g} \chi_{p,r}(E \rightarrow E') \, dE'}
    {\displaystyle \sum_r \sigma_r(E) \nu_{p,r}(E)},

.. math::
    :label: chi-delayed

    \chi_{d,g}(E) = \frac{\displaystyle \sum_r \sigma_r(E) \nu_{d,r}(E)
    \int_{E_{g-1}}^{E_g} \chi_{d,r}(E \rightarrow E') \, dE'}
    {\displaystyle \sum_r \sigma_r(E) \nu_{d,r}(E)},

and the spectrum of all fission neutrons,

.. math::
    :label: chi-total

    \chi_{g}(E) = \frac{\displaystyle \sum_r \sigma_r(E) \left[ \nu_{p,r}(E)
    \int_{E_{g-1}}^{E_g} \chi_{p,r} \, dE' + \sum_d \nu_{d,r}(E)
    \int_{E_{g-1}}^{E_g} \chi_{d,r} \, dE' \right]}
    {\displaystyle \sum_r \sigma_r(E) \left[ \nu_{p,r}(E) + \sum_d
    \nu_{d,r}(E) \right]},

where :math:`\sigma_r` is the cross section of reaction :math:`r`. With one
fission reaction the cross sections cancel, and :eq:`chi-total` is the yield-weighted
average of the prompt and delayed spectra, :math:`(1 - \beta) \chi_p +
\sum_d \beta_d \chi_d` in terms of the delayed neutron fractions
:math:`\beta_d = \nu_d / \nu`.

--------------
Calculation
--------------

The fission spectra can take any of the forms of
:ref:`methods_continuum`: tabulated, Maxwell, evaporation, Watt or general
evaporation spectra, Kalbach-Mann or correlated data, usually in the
laboratory frame and isotropic. NDPP integrates each distribution of each
neutron product over the outgoing groups and over all cosines, as a single
cosine bin :math:`[-1, 1]`, in the frame of its data, and normalizes it over
the groups. The distributions of a product are summed with their
applicabilities and weighted by the product's yield; the yield-weighted
spectra of the delayed groups and the prompt spectrum are added to form the
numerator of :eq:`chi-total`.

Each fission reaction is tabulated on its own incoming energy grid, from the
larger of its threshold and the bottom of the group structure to the top, as
described in :ref:`methods_energy_grid`. With partial fission reactions, the
reactions are then combined on the union of their grids and the grid of the
fission cross section, with each reaction's results interpolated linearly
and weighted by its cross section. Finally, each spectrum is normalized to
one over the stored outgoing groups at each incoming energy, which divides
out the denominators of :eq:`chi-prompt` to :eq:`chi-total`.

Every spectrum is stored on the same incoming energy grid, with its own range
of non-zero outgoing groups (:ref:`usersguide_output`).
