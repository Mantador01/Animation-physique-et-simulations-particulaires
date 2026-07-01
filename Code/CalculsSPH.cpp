/*
 * CalculsSPH.cpp :
 * Copyright (C) 2017 Florence Zara, LIRIS
 *               florence.zara@liris.univ-lyon1.fr
 *               http://liris.cnrs.fr/florence.zara/
 *
 * Utilisation du code :
 * https://www.cs.cornell.edu/~bindel/class/cs5220-f11/code/sph.pdf
 *
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published
 * by the Free Software Foundation; either version 2.1 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
 */


/** \file CalculsSPH.cpp
Programme calculant pour  un fluide son etat au pas de temps suivant (methode d 'Euler semi-implicite) en utilisant la methode SPH (Smoothed Particles Hydrodynamics):
principales fonctions de calculs.  
\brief Fonctions de calculs pour un fluide avec methode SPH.
*/ 

#include <stdio.h>
#include <math.h>
#include <vector>
#include <iostream>

#include "vec.h"
#include "ObjetSimule.h"
#include "ObjetSimuleSPH.h"
#include "Viewer.h"

using namespace std;



/**
 * Calcul des densites des particules.
 * Formule :
 *  \rho_i = \frac{4m}{\pi h^8} \sum_{j \in N_i} (h^2 - r^2)^3.
 */
void ObjetSimuleSPH::CalculDensite()
{
    const float C = 4.0f / (float(M_PI) * pow(h, 8.0f));

    for(int i = 0; i < _Nb_Sommets; ++i)
    {
        float rho_i = 0.0f;

        const Vector &pi = P[i];

        for(int j = 0; j < _Nb_Sommets; ++j)
        {
            const Vector &pj = P[j];
            Vector rij = pi - pj;
            float r2 = dot(rij, rij);

            if(r2 < h * h)
            {
                float term = h * h - r2;
                rho_i += M[j] * C * term * term * term;
            }
        }

        rho[i] = rho_i;
    }

}

void ObjetSimuleSPH::CalculInteraction(float visco)
{
    CalculDensite();

    for(int i = 0; i < _Nb_Sommets; ++i)
        Force[i] = Vector(0.0f, 0.0f, 0.0f);

    float h4 = pow(h, 4.0f);
    float common_coeff = 1.0f / (float(M_PI) * h4);

    for(int i = 0; i < _Nb_Sommets; ++i)
    {
        Vector f_int(0.0f, 0.0f, 0.0f); 

        for(int j = 0; j < _Nb_Sommets; ++j)
        {
            if(i == j) continue; 

            Vector rij = P[i] - P[j];
            float r = length(rij);

            if(r > 0.0f && r < h)
            {
                float q = r / h;
                
                float termPress = 15.0f * bulk * (rho[i] + rho[j] - 2.0f * rho0);
                termPress *= (1.0f - q) / q;
                Vector vecPress = termPress * rij;

                Vector vij = V[i] - V[j];
                Vector vecVisc = -40.0f * visco * vij;

                float scalarPart = (M[j] / rho[j]) * common_coeff * (1.0f - q);
                
                f_int = f_int + scalarPart * (vecPress + vecVisc);
            }
        }

        if(rho[i] > 0.0001f)
            Force[i] = f_int / rho[i];
    }
}




/**
 * Gestion des collisions.
 * Notre condition aux limites correspond à une frontière inélastique
 * avec un coefficient de restitution spécifié < 1. Quand
 * une particule frappe une barrière verticale ([[which = 0]]) ou horizontale
 * barrier ([[which = 1]]), nous le traitons avec [[damp_reflect]].
 * Cela réduit la distance totale parcourue en fonction du temps écoulé depuis
 * la collision reflète, amortit les vitesses, et reflète
 * quels que soient les composants de la solution à refléter.
 */

void ObjetSimuleSPH::damp_reflect(int frontiere, float barrier, int indice_part)
{
    /// frontiere : indique quelle frontiere (x, y, z) du domaine est concernee
    const float damping = 0.75f;

    Vector &x = P[indice_part];
    Vector &v = V[indice_part];



    if(frontiere == 0) // X
    {
        if(x.x < barrier)
        {
            x.x = barrier;
            if(v.x < 0.0f) v.x = -damping * v.x;
        }
        else if(x.x > barrier)
        {
            x.x = barrier;
            if(v.x > 0.0f) v.x = -damping * v.x;
        }
    }
    else if(frontiere == 1) // Y
    {
        if(x.y < barrier)
        {
            x.y = barrier;
            if(v.y < 0.0f) v.y = -damping * v.y;
        }
        else if(x.y > barrier)
        {
            x.y = barrier;
            if(v.y > 0.0f) v.y = -damping * v.y;
        }
    }
    else if(frontiere == 2) // Z
    {
        if(x.z < barrier)
        {
            x.z = barrier;
            if(v.z < 0.0f) v.z = -damping * v.z;
        }
        else if(x.z > barrier)
        {
            x.z = barrier;
            if(v.z > 0.0f) v.z = -damping * v.z;
        }
    }

}


/**
 * Gestion des collisions.
 * Pour chacune des particules nous verifions la reflection
 * avec chacun des 4 murs du domaine.
 */
void ObjetSimuleSPH::Collision()
{
    for(int i = 0; i < _Nb_Sommets; ++i)
    {
        if(P[i].x < 0.0f)
            damp_reflect(0, 0.0f, i);
        else if(P[i].x > 3.0f)
            damp_reflect(0, 3.0f, i);

        if(P[i].y < 0.0f)
            damp_reflect(1, 0.0f, i);
        else if(P[i].y > 3.0f)
            damp_reflect(1, 3.0f, i);

        if(P[i].z < 0.0f)
            damp_reflect(2, 0.0f, i);
        else if(P[i].z > 3.0f)
            damp_reflect(2, 3.0f, i);
    }
}