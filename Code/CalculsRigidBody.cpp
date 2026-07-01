/*
 * CalculsRigidBody.cpp :
 * Copyright (C) 2016 Florence Zara, LIRIS
 *               florence.zara@liris.univ-lyon1.fr
 *               http://liris.cnrs.fr/florence.zara/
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

/** \file CalculsMSS.cpp
 Programme calculant pour chaque particule i d un MSS son etat au pas de temps suivant
 (methode d 'Euler semi-implicite) : principales fonctions de calculs.
 \brief Fonctions de calculs de la methode semi-implicite sur un systeme masses-ressorts.
 */

#include <stdio.h>
#include <math.h>
#include <vector>
#include <iostream>

#include "vec.h"
#include "ObjetSimule.h"
#include "ObjetSimuleRigidBody.h"
#include "Viewer.h"

using namespace std;

/*
 * Calcul de la masse de l objet rigide
 */
void ObjetSimuleRigidBody::CalculMasse()
{
	_Mass = 0.0f;
	_BaryCentre = Vector(0.0f, 0.0f, 0.0f);

	std::vector<Particule *> &particules = _SystemeMasseRessort->GetPartList();

	for(size_t i = 0; i < particules.size(); ++i)
	{
		Particule *particule = particules[i];
		float mi = particule->GetMass();
		const Vector &pi = particule->GetPosition();

		_Mass += mi;
		_BaryCentre = _BaryCentre + mi * pi;
	}

	if(_mass_scale != 1.0f)
		_Mass *= _mass_scale;

	if(_Mass > 0.0f)
		_BaryCentre = (1.0f / _Mass) * _BaryCentre;
	else
		_BaryCentre = _Position;
}

float ObjetSimuleRigidBody::mass() const { return _Mass; }
float ObjetSimuleRigidBody::x() const { return _Position.x; }

float ObjetSimuleRigidBody::vx() const
{
    if(_Mass > 0.0f) return _QuantiteMouvement.x / _Mass;
    return 0.0f;
}

void ObjetSimuleRigidBody::setX(float nx) { _Position.x = nx; }

void ObjetSimuleRigidBody::setVx(float nvx)
{
    _Vitesse.x = nvx;
    _QuantiteMouvement.x = _Mass * nvx;
}

void ObjetSimuleRigidBody::setRotationIdentity()
{
    _Rotation.m_Values[0] = 1.f; _Rotation.m_Values[1] = 0.f; _Rotation.m_Values[2] = 0.f;
    _Rotation.m_Values[3] = 0.f; _Rotation.m_Values[4] = 1.f; _Rotation.m_Values[5] = 0.f;
    _Rotation.m_Values[6] = 0.f; _Rotation.m_Values[7] = 0.f; _Rotation.m_Values[8] = 1.f;

    _MomentCinetique = Vector(0.f, 0.f, 0.f);
    _VitesseAngulaire = Vector(0.f, 0.f, 0.f);
    _RotationDerivee = Matrix::NullMatrix();
}

void ObjetSimuleRigidBody::syncFromState()
{
    std::vector<Particule *> &particules = _SystemeMasseRessort->GetPartList();
    for(size_t i = 0; i < particules.size(); ++i)
    {
        const Vector &r0i = _ROi[i];
        Vector ri = _Rotation * r0i + _Position;
        if(i < P.size()) P[i] = ri;
    }
}


void ObjetSimuleRigidBody::CalculIBody()
{
	// _Ibody = Matrix::NullMatrix();

	// std::vector<Particule *> &particules = _SystemeMasseRessort->GetPartList();

	// Matrix identite = Matrix::UnitMatrix();

	// for(size_t i = 0; i < particules.size(); ++i)
	// {
	// 	Particule *particule = particules[i];
	// 	float mi = particule->GetMass();

	// 	Vector r0i = particule->GetPosition() - _Position;

	// 	float r2 = dot(r0i, r0i);
	// 	Matrix outer = MultiplyTransposedAndOriginal(r0i);

	// 	_Ibody += mi * (r2 * identite - outer);
	// }

	// _IbodyInv = _Ibody.InverseConst();
}


/*
 * Calcul de l etat de l objet rigide.
 */
void ObjetSimuleRigidBody::CalculStateX()
{
	Matrix Rt = _Rotation.TransposeConst();
	_InertieTenseurInv = _Rotation * _IbodyInv * Rt;

	if(_Mass > 0.0f)
		_Vitesse = (1.0f / _Mass) * _QuantiteMouvement;
	else
		_Vitesse = Vector(0.0f, 0.0f, 0.0f);

	_VitesseAngulaire = _InertieTenseurInv * _MomentCinetique;
}



/*
 * Calcul de la derivee de l etat : d/dt X(t).
 */
void ObjetSimuleRigidBody::CalculDeriveeStateX(Vector gravite)
{
	_Force = Vector(_Mass * gravite.x,
					_Mass * gravite.y,
					_Mass * gravite.z);

	_Torque = Vector(0.0f, 0.0f, 0.0f);

	Matrix W = Matrix::NullMatrix();
	Vector w = _VitesseAngulaire;

	W(0) = 0.0f;      W(1) = -w.z;      W(2) =  w.y;
	W(3) =  w.z;      W(4) = 0.0f;      W(5) = -w.x;
	W(6) = -w.y;      W(7) =  w.x;      W(8) = 0.0f;

	_RotationDerivee = W * _Rotation;
}
/**
 * Schema integration pour obbtenir X(t+dt) en fct de X(t) et d/dt X(t)
 */
void ObjetSimuleRigidBody::Solve(float visco)
{
	const float dt = _delta_t;

	_QuantiteMouvement = _QuantiteMouvement + dt * _Force;
	_MomentCinetique   = _MomentCinetique   + dt * _Torque;

	if(visco > 0.0f)
	{
		_QuantiteMouvement = (1.0f - visco) * _QuantiteMouvement;
		_MomentCinetique   = (1.0f - visco) * _MomentCinetique;
	}

	if(_Mass > 0.0f)
		_Vitesse = (1.0f / _Mass) * _QuantiteMouvement;
	else
		_Vitesse = Vector(0.0f, 0.0f, 0.0f);

	_Position = _Position + dt * _Vitesse;

	_Rotation = _Rotation + dt * _RotationDerivee;

	Vector c0 = _Rotation.GetColumn(0);
	Vector c1 = _Rotation.GetColumn(1);
	Vector c2 = _Rotation.GetColumn(2);

	if(length(c0) > 0.0f) c0 = normalize(c0);
	if(length(c1) > 0.0f)
	{
		c1 = c1 - dot(c0, c1) * c0;
		if(length(c1) > 0.0f) c1 = normalize(c1);
	}
	c2 = cross(c0, c1);

	_Rotation.m_Values[0] = c0.x; _Rotation.m_Values[3] = c0.y; _Rotation.m_Values[6] = c0.z;
	_Rotation.m_Values[1] = c1.x; _Rotation.m_Values[4] = c1.y; _Rotation.m_Values[7] = c1.z;
	_Rotation.m_Values[2] = c2.x; _Rotation.m_Values[5] = c2.y; _Rotation.m_Values[8] = c2.z;

	std::vector<Particule *> &particules = _SystemeMasseRessort->GetPartList();

	for(size_t i = 0; i < particules.size(); ++i)
	{
		const Vector &r0i = _ROi[i];
		Vector ri = _Rotation * r0i + _Position;

		if(i < P.size())
			P[i] = ri;
	}

}//void


/**
 * Gestion des collisions avec le sol.
 */
void ObjetSimuleRigidBody::Collision()
{
	const Vector planePoint(0.0f, -5.0f, 0.0f);
	const Vector planeNormal(0.0f, 0.9396926f, 0.3420201f);

	const float dist = dot(planeNormal, _Position - planePoint);

	if(dist < 0.0f)
	{
		_Position = _Position - dist * planeNormal;

		const float vn = dot(_Vitesse, planeNormal);
		Vector v_n = vn * planeNormal;
		Vector v_t = _Vitesse - v_n;

		if(vn < 0.0f)
		{
			const float restitution = 0.0f;
			const float friction   = 0.2f; 

			Vector v_n_new = -restitution * v_n;
			v_t =  v_t * (1.0f - friction);

			_Vitesse = v_t + v_n_new;
		}

		_QuantiteMouvement = _Mass * _Vitesse;

		std::vector<Particule *> &particules = _SystemeMasseRessort->GetPartList();
		for(size_t i = 0; i < particules.size(); ++i)
		{
			const Vector &r0i = _ROi[i];
			Vector ri = _Rotation * r0i + _Position;

			if(i < P.size())
				P[i] = ri;
		}
	}
    
}// void

