/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Sangwoo Kim, Korea Institute of Energy Research
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "kohSigma.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace sigmaModels
{
defineTypeNameAndDebug(kohSigma, 0);

addToRunTimeSelectionTable(sigmaModel, kohSigma, dictionary);
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::sigmaModels::kohSigma::kohSigma
(
    const fvMesh& mesh,
    const dictionary& sigmaDictionary
)
:
    sigmaModel(mesh, sigmaDictionary),
    w_(sigmaDictionary_.get<scalar>("w")),
    TName_(sigmaDictionary_.getOrDefault<word>("T", "T")),
    epsilon_(sigmaDictionary_.getOrDefault<scalar>("epsilon", 1.0)),
    tau_(sigmaDictionary_.getOrDefault<scalar>("tau", 1.0))
{
    // tau divides the conductivity: it must be positive
    if (tau_ <= 0)
    {
        FatalErrorInFunction
            << "kohSigma: tau (tortuosity) must be > 0; got tau = " << tau_
            << exit(FatalError);
    }

    // Sanity check: the correlation must give a physically reasonable result
    // at the reference point w=6.9 mol/L (~30 wt% KOH), T=353.15 K (80 C).
    // Expected: ~100-140 S/m. A value far outside this window indicates a
    // unit-convention error (the S/cm vs S/m factor of 100).
    const scalar wRef = 6.9;
    const scalar Tref = 353.15;
    const scalar sigRef = 100.0 *
    (
        -2.041*wRef
        - 0.0028*wRef*wRef
        + 0.005332*wRef*Tref
        + 207.2*wRef/Tref
        + 0.001043*wRef*wRef*wRef
        - 0.0000003*wRef*wRef*Tref*Tref
    );

    if (sigRef < 50.0 || sigRef > 300.0)
    {
        FatalErrorInFunction
            << "kohSigma sanity check FAILED: Gilliam correlation at "
            << "w=6.9 mol/L, T=353.15 K gives " << sigRef
            << " S/m; expected ~100-140 S/m.  Check unit convention."
            << exit(FatalError);
    }
    else
    {
        Info<< "kohSigma: sanity check OK  "
            << "(w=6.9 mol/L, T=353.15 K -> sigma = "
            << sigRef << " S/m, expected ~100-140 S/m)" << nl;
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::sigmaModels::kohSigma::~kohSigma()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::sigmaModels::kohSigma::correct(volScalarField& sigmaField) const
{
    const scalarField& T =
        mesh_.lookupObject<volScalarField>(TName_).internalField();

    // Porosity/tortuosity correction factor (1 without diaphragm parameters)
    const scalar porFactor = epsilon_/tau_;

    // Floor value: keeps sigma positive outside the validity window
    const scalar sigFloor = 1.0e-6;

    forAll(cellZoneIDs_, zoneI)
    {
        const labelList& cells = mesh_.cellZones()[cellZoneIDs_[zoneI]];

        forAll(cells, i)
        {
            const label cellI = cells[i];
            const scalar Ti = T[cellI];

            // Gilliam et al. (2007): the coefficients are in S/cm;
            // multiply by 100 to obtain S/m.
            const scalar sigSm = 100.0 *
            (
                -2.041*w_
                - 0.0028*w_*w_
                + 0.005332*w_*Ti
                + 207.2*w_/Ti
                + 0.001043*w_*w_*w_
                - 0.0000003*w_*w_*Ti*Ti
            );

            sigmaField[cellI] = Foam::max(sigSm*porFactor, sigFloor);
        }
    }
}


// ************************************************************************* //
