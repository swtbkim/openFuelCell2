/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Sangwoo Kim, Korea Institute of Energy Research
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::sigmaModels::kohSigma

Description
    Ionic conductivity of aqueous KOH electrolyte from the Gilliam et al.
    (2007) correlation, as a function of molarity w [mol/L] and temperature
    T [K]:

        sigma [S/m] = 100 * (
            -2.041*w - 0.0028*w^2 + 0.005332*w*T + 207.2*w/T
            + 0.001043*w^3 - 0.0000003*w^2*T^2 )

    The factor of 100 converts from S/cm (the unit of the published
    coefficients) to S/m.

    An optional diaphragm porosity/tortuosity correction is applied when
    epsilon and tau are given:

        sigma_eff = sigma * (epsilon / tau)

    Valid range: w = 0-12 mol/L, T = 273-373 K. Results below a small
    positive floor (1e-6 S/m) are replaced by that floor.

    Reference:
        Gilliam et al. (2007), Int. J. Hydrogen Energy, 32, 359-364.

Usage
    Free electrolyte zone:
    \verbatim
        sigmaModel  kohSigma;
        kohSigmaCoeffs
        {
            cellZone  ccl;
            w         6.9;     // mol/L (~30 wt% KOH)
            T         T;       // temperature field name (default "T")
        }
    \endverbatim

    Diaphragm zone:
    \verbatim
        sigmaModel  kohSigma;
        kohSigmaCoeffs
        {
            cellZone  membrane;
            w         6.9;
            epsilon   0.55;    // diaphragm porosity [-] (default 1)
            tau       1.35;    // tortuosity [-] (default 1)
        }
    \endverbatim

SourceFiles
    kohSigma.C
\*---------------------------------------------------------------------------*/

#ifndef kohSigma_H
#define kohSigma_H

#include "sigmaModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace sigmaModels
{

// * * * * * * * * * * * * * Class kohSigma Declaration  * * * * * * * * * * //

class kohSigma
:
    public sigmaModel
{
    // Private data

        //- KOH molarity [mol/L], constant over the zone
        scalar w_;

        //- Temperature field name
        word TName_;

        //- Diaphragm porosity [-] (1 if not set: no correction)
        scalar epsilon_;

        //- Diaphragm tortuosity [-] (1 if not set: no correction)
        scalar tau_;


public:
    //- Runtime type information
    TypeName("kohSigma");


    // Constructors

        //- Construct from components
        kohSigma(const fvMesh& mesh, const dictionary& sigmaDictionary);


    //- Destructor
    virtual ~kohSigma();


    // Member Functions

        //- Set the conductivity [S/m] in the cells of the zone
        virtual void correct(volScalarField& sigmaField) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace sigmaModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
