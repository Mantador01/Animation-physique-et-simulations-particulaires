/*
 * Scene.cpp : Scene 3D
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

/** \file Scene.cpp
\brief Definition du graphe de scene. 
Appel des differentes fonctions sur l'ensemble des noeuds du graphe de scene. 
*/



/** Librairie de base **/
#include <list>
#include <string>
#include <iostream>

#include <limits>
#include <algorithm>


#include <vector>
#include <cmath>

#include "vec.h"

/** Fichiers de l application **/
#include "Noeuds.h"
#include "Scene.h"
#include "ObjetSimuleRigidBody.h"




/**
* Constructeur de la class Scene. 
 */
Scene::Scene(std::string Fichier_Param, int NbObj)
{
    /// Nombre d objets presents dans la scene
    _NbObj = NbObj;
    
	// Lecture du fichier de parametres : 
	// recuperation de la gravite et de la viscosite
	Param(Fichier_Param);
    
}



/**
* Ajoute un enfant dans le graphe de scene. 
 */
void Scene::attache(Noeud *n)
{ 
	_enfants.push_back(n); 
}


/** 
* Renvoie le nom des enfants du graphe de scene. 
*/
void Scene::getName()
{
	ListeNoeuds::iterator e;
	std::cout << "----------------- Objets de la scene : " ;
	
	for(e=_enfants.begin(); e!=_enfants.end(); e++)
	{
		std::cout << (*e)->getName() << " " ;
	}
	
	std::cout << " " << std::endl;
}


/**
* Initialisation des enfants du graphe de scene.
 */
void Scene::initObjetSimule()
{
	//std::cout << "----------------- Scene::initObjetSimule()-------------" << std::endl;
    
	ListeNoeuds::iterator e;
    int i = 0;
	
	for(e=_enfants.begin(); e!=_enfants.end(); e++)
	{
        std::cout << "-------------------------------------- " << std::endl;

        std::cout << "Initialisation de l objet " << _type_objet[i] << std::endl;

		(*e)->initObjetSimule();
        
        i++;
        
	}

    
    //std::cout << "----------------- FIN -- Scene::initObjetSimule()-------------" << std::endl;

}


/**
 * Creation du maillage (servant a l affichage) des enfants du graphe de scene.
 */
void Scene::initMeshObjet()
{
    //std::cout << "----------------- Scene::initMeshObjet()-------------" << std::endl;
    
    ListeNoeuds::iterator e;
    int i = 0;
    
    for(e=_enfants.begin(); e!=_enfants.end(); e++)
    {
        std::cout << "-------------------------------------- " << std::endl;

        std::cout << "Pour objet " << _type_objet[i] << std::endl;

        (*e)->initMeshObjet();
        
        i++;
        
    }
    std::cout << "-------------------------------------- " << std::endl;

    
    //std::cout << "----------------- FIN -- Scene::initMeshObjet()-------------" << std::endl;
    
}



/**
 * Simulation des enfants du graphe de scene.
 */
void Scene::Simulation(int Tps)
{

    if(!_pi_mode)
    {
        ListeNoeuds::iterator e;
        for(e=_enfants.begin(); e!=_enfants.end(); ++e)
            (*e)->Simulation(_g, _visco, Tps);
        return;
    }

    if(!_pi_initialized)
    {
        std::vector<ObjetSimuleRigidBody*> rigs;
        int idx = 0;
        for(auto it=_enfants.begin(); it!=_enfants.end(); ++it, ++idx)
        {
            if(idx < _NbObj && _type_objet[idx] != "rigid")
    			continue;

            if(auto* rb = dynamic_cast<ObjetSimuleRigidBody*>(*it))
                rigs.push_back(rb);
        }

        if(rigs.size() < 2)
        {
            std::cerr << "[PI] pimode=1 mais moins de 2 objets 'rigid' dans la scene.\n";
            _pi_done = true;
            _pi_initialized = true;
            return;
        }

        ObjetSimuleRigidBody* a = rigs[0];
        ObjetSimuleRigidBody* b = rigs[1];
        if(a->x() <= b->x()) { _pi_left = a; _pi_right = b; }
        else                 { _pi_left = b; _pi_right = a; }

        _pi_collision_count = 0;
        _pi_done = false;
        _pi_printed = false;
        _pi_initialized = true;

        _pi_left->setRotationIdentity();
        _pi_right->setRotationIdentity();
        _pi_left->syncFromState();
        _pi_right->syncFromState();

        std::cout << "[PI init] left: x=" << _pi_left->x()
                  << " vx=" << _pi_left->vx()
                  << " m=" << _pi_left->mass() << "\n";
        std::cout << "[PI init] right: x=" << _pi_right->x()
                  << " vx=" << _pi_right->vx()
                  << " m=" << _pi_right->mass() << "\n";
    }

    if(_pi_done) return;

    struct Block
    {
        double m;
        double x;
        double v;
        ObjetSimuleRigidBody* obj;
    };

    Block A{ (double)_pi_left->mass(),  (double)_pi_left->x(),  (double)_pi_left->vx(),  _pi_left  };
    Block B{ (double)_pi_right->mass(), (double)_pi_right->x(), (double)_pi_right->vx(), _pi_right };

    // Toujours garder A à gauche
    if(A.x > B.x) std::swap(A, B);

    const double WALL = (double) _pi_wall_x;
    const double EPS  = 1e-9;

    double remaining = (double) _pi_frame_dt * (double) _pi_speed;

    while(remaining > 0.0 && !_pi_done)
    {
        double t_wall = std::numeric_limits<double>::infinity();
        if(A.v < -EPS)
            t_wall = (A.x - WALL) / (-A.v);

		const double rA = 1.0;
		const double rB = 1.0;

		const double gap = (B.x - A.x) - (rA + rB);

		double t_block = std::numeric_limits<double>::infinity();
		const double rel = A.v - B.v;
		if(gap > EPS && rel > EPS)
			t_block = gap / rel;

        double t_next = remaining;
        if(t_wall  < t_next) t_next = t_wall;
        if(t_block < t_next) t_next = t_block;
        if(t_next < 0.0) t_next = 0.0;

        A.x += A.v * t_next;
        B.x += B.v * t_next;
        remaining -= t_next;

        const bool hit_wall  = (t_wall  <= t_next + 1e-12);
        const bool hit_block = (t_block <= t_next + 1e-12);

        if(hit_wall)
        {
            A.x = WALL;
            A.v = -A.v;
            _pi_collision_count++;
        }

        if(hit_block)
        {
			B.x = A.x + (rA + rB);


            const double u1 = A.v;
            const double u2 = B.v;
            const double m1 = A.m;
            const double m2 = B.m;
            const double denom = (m1 + m2);

            const double nv1 = ((m1 - m2) / denom) * u1 + ((2.0 * m2) / denom) * u2;
            const double nv2 = ((2.0 * m1) / denom) * u1 + ((m2 - m1) / denom) * u2;

            A.v = nv1;
            B.v = nv2;
            _pi_collision_count++;
        }

        if(A.x > B.x) std::swap(A, B);

        if(B.x >= A.x - 1e-9 && A.v >= -EPS && B.v >= -EPS && B.v >= A.v - 1e-9)
            _pi_done = true;

        if(A.x < WALL - 1e-6)
            A.x = WALL;
    }

    A.obj->setX((float)A.x);
    A.obj->setVx((float)A.v);
    A.obj->syncFromState();

    B.obj->setX((float)B.x);
    B.obj->setVx((float)B.v);
    B.obj->syncFromState();

    static int frame = 0;
    if(frame < 120)
    {
        std::cout << "[PI step] A(x="<<A.x<<" v="<<A.v<<" m="<<A.m<<") | "
                  << "B(x="<<B.x<<" v="<<B.v<<" m="<<B.m<<") | "
                  << "count="<<_pi_collision_count << std::endl;
    }
    frame++;

    if(_pi_done && !_pi_printed)
    {
        std::cout << "[PI] collisions = " << _pi_collision_count << std::endl;
        _pi_printed = true;
    }
}


/**
 * Gestion des collisions.
 */
void Scene::Collision()
{
    //std::cout << "----------------- Scene::Collision()-------------" << std::endl;
    if(_pi_mode) return;
    ListeNoeuds::iterator e;
    
    for(e=_enfants.begin(); e!=_enfants.end(); e++)
    {
        (*e)->Collision();
    }

    for(auto it=_enfants.begin(); it!=_enfants.end(); ++it)
    (*it)->Collision();
}

void Scene::resetPi()
{
    _pi_initialized = false;
    _pi_done = false;
    _pi_collision_count = 0;
    _pi_left = nullptr;
    _pi_right = nullptr;
    _pi_printed = false;
}


/**
* Interation de l utilisateur avec chacun des enfants. 
*/
void Scene::Interaction(Vector MousePos)
{
	//std::cout << "----------------- Scene::interaction()-------------" << std::endl;
    
	ListeNoeuds::iterator e;
	
	// Appel de la fonction interaction pour chacun des enfants
	for(e=_enfants.begin(); e!=_enfants.end(); e++)
	{
		(*e)->Interaction(MousePos);
	}
}


/*
 * Modification de la gravite de la scene.
 */
void Scene::setGravite(Vector g)
{
    // Vecteur de gravite
    _g = g;
    
}


/*
 * Modification de la viscosite du milieu. 
 */
void Scene::setVisco(float visco)
{
	// Viscosite du milieu
	_visco = visco;
}
