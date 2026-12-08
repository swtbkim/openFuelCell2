/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::volumeCoupling

Description
    Volume electrochemistry: the first outer iteration of a time step solves
    all sub-meshes, later iterations re-solve only the potential equations
    with refreshed Newton-linearized reaction sources. Iterations stop after
    nCouplingIter or once the maximum cell-potential change of an iteration
    falls below couplingTolerance [V]. Reaction currents are finally
    resolved where an electric region requests reactionResolvedCurrent.

SourceFiles
    volumeCoupling.C
\*---------------------------------------------------------------------------*/

#ifndef volumeCoupling_H
#define volumeCoupling_H

#include "couplingModel.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class volumeCoupling Declaration
\*---------------------------------------------------------------------------*/

class volumeCoupling
:
    public couplingModel
{
public:
    //- Runtime type information
    TypeName("volume");

    // Constructors
        //- Construct for the declared sub-mesh models.
        explicit volumeCoupling(regionTypeList& regions);

    // Member Functions
        //- Advance flow, species and potentials for one time step.
        virtual void solve(const label nCouplingIter, const scalar tolerance);
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
