/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "volumeCoupling.H"
#include "regionTypeList.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(volumeCoupling, 0);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::volumeCoupling::volumeCoupling(regionTypeList& regions)
:
    couplingModel(regions)
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::volumeCoupling::solve
(
    const label nCouplingIter,
    const scalar tolerance
)
{
    for (label couplingIter = 0; couplingIter < nCouplingIter; ++couplingIter)
    {
        Info<< "\nElectrochemical coupling iteration " << couplingIter + 1
            << '/' << nCouplingIter << nl << endl;

        correct();

        // Solve flow/species once, then refresh only the electric fields.
        if (couplingIter == 0)
        {
            regions_.solve();
        }
        else
        {
            regions_.solveElectric();
        }

        // Potential change of this iteration [V], including the controlled
        // collector potential through its adjacent cells.
        const scalar change = regions_.potentialChange();
        Info<< "Coupling iteration " << couplingIter + 1
            << ": max potential change = " << change << " V" << endl;

        if (change < tolerance)
        {
            Info<< "Coupling converged: change below couplingTolerance "
                << tolerance << " V" << endl;
            break;
        }
    }

    regions_.finalizeReactionCurrents();
}


// ************************************************************************* //
