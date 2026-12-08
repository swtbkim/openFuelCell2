/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::surfaceCoupling

Description
    Independent paired-face electrochemistry. Each time step refreshes the
    regions and the surface model once, solves the regions and finalizes the
    boundary state; outer-iteration controls are not used. The owned model's
    heat is added to the main mesh after the regional mapping.

SourceFiles
    surfaceCoupling.C
\*---------------------------------------------------------------------------*/

#ifndef surfaceCoupling_H
#define surfaceCoupling_H

#include "couplingModel.H"

namespace Foam
{

class surfaceReactionModel;

/*---------------------------------------------------------------------------*\
                       Class surfaceCoupling Declaration
\*---------------------------------------------------------------------------*/

class surfaceCoupling
:
    public couplingModel
{
        //- Selected surface model; destroyed before the sub-meshes it uses.
        autoPtr<surfaceReactionModel> model_;

public:
    //- Runtime type information
    TypeName("surface");

    // Constructors
        //- Take ownership of the selected surface model.
        surfaceCoupling
        (
            regionTypeList& regions,
            autoPtr<surfaceReactionModel>&& model
        );

    //- Destructor
    virtual ~surfaceCoupling();

    // Member Functions
        //- Refresh regions, then the surface-reaction state.
        virtual void correct();

        //- Solve regions once and finalize the surface boundary state.
        virtual void solve(const label nCouplingIter, const scalar tolerance);

        //- Add the surface-reaction heat to the main mesh.
        virtual void addHeat(fuelCellSystem&) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
