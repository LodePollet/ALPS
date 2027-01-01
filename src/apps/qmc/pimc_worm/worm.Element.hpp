/*****************************************************************************
*
* ALPS Project Applications
*
* Copyright (C) 2021-2026 by Jonas Greitemann, Nicolas Sadoune and Lode Pollet
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

#ifndef worm_Element_HPP
#define worm_Element_HPP

#pragma once
#include <iostream>
#include <cmath>
#include <vector>
#include <list>
#include <stdint.h>

#include <alps/hdf5/archive.hpp>
#include <alps/hdf5/vector.hpp>

#include "alps_lattice.hpp"
#include "model.hpp"

#include <cstddef>

// ZC is the largest number of neighbors of a site (worm.hpp).
template <std::size_t ZC> class Element;  // forward declaration

#if defined DSTRUC_AVL
#include "avl_tree.hpp"

template <std::size_t ZC>
class AVL_diagram : public AVL::tree<Element<ZC>> {
public:
    using typename AVL::tree<Element<ZC>>::iterator;
    using typename AVL::tree<Element<ZC>>::const_iterator;

    
    static void print_name(std::ostream& os) {
        os << "# config : DSTRUC                                   : AVL\n";

    }

    using AVL::tree<Element<ZC>>::insert;
    inline iterator insert(const_iterator pos, const Element<ZC>& v) {
        return insert(v);
    }
    inline iterator insert(const_iterator pos, Element<ZC>&& v) {
        return insert(std::move(v));
    }
};

template <std::size_t ZC> using Diagram_type = AVL_diagram<ZC>;


#elif defined DSTRUC_LIST
#include <list>

template <std::size_t ZC>
class list_diagram : public std::list<Element<ZC>> {
public:
    using typename std::list<Element<ZC>>::iterator;
    using typename std::list<Element<ZC>>::const_iterator;
    using std::list<Element<ZC>>::size;
    using std::list<Element<ZC>>::begin;
    using std::list<Element<ZC>>::end;

    
    static void print_name(std::ostream& os) {
        os << "# config : DSTRUC                                   : LIST\n";
    }

    iterator at(size_t i) {
        if (i >= size())
            return end();
        iterator it = begin();
        for (; i > 0; --i)
            ++it;
        return it;
    }
    const_iterator at(size_t i) const {
        if (i >= size())
            return end();
        const_iterator it = begin();
        for (; i > 0; --i)
            ++it;
        return it;
    }
};

template <std::size_t ZC> using Diagram_type = list_diagram<ZC>;

#elif defined DSTRUC_LIST_STACK
#include "list_stack.hpp"

template <std::size_t ZC>
class list_stack_diagram : public list_stack<Element<ZC>> {
public:

    static void print_name(std::ostream& os) {
        os << "# config : DSTRUC                                   : LIST_STACK\n";
    }
};

template <std::size_t ZC> using Diagram_type = list_stack_diagram<ZC>;
#endif



template <std::size_t ZC>
class Element
{
 public:
    using StateType = model::StateType;
    using SiteIndex = alps_lattice::SiteIndex;
    using iterator = typename Diagram_type<ZC>::iterator;

  Element() {};
  Element(const StateType n0, const StateType n1, const SiteIndex s0, 
          const double t, const int color, const iterator v[]) {
    mTime = t;
    mBefore = n0;
    mAfter = n1;
    mLink = s0;
    mColor = color;
    for (std::size_t i = 0; i < ZC; i++) mAssoc[i] = v[i];
  }
  Element(const StateType n0, const StateType n1, const SiteIndex s0, const double t, const int color) {
    mTime = t;
    mBefore = n0;
    mAfter = n1;
    mLink = s0;
    mColor = color;
  }

  void init(const StateType n0, const StateType n1, const SiteIndex s0, const double t, const int col) {
    mTime = t;
    mBefore = n0;
    mAfter = n1;
    mLink = s0;
    mColor = col;
  }
  void init(const StateType n0, const StateType n1, const SiteIndex s0, 
            const double t, const int col, iterator v[] ) {
    mTime = t;
    mBefore = n0;
    mAfter = n1;
    mLink = s0;
    mColor = col;
    for (std::size_t i = 0; i < ZC; i++) mAssoc[i] = v[i];
  }
  ~Element() {}
  Element(const Element& src) 
    : mTime(src.mTime), mBefore(src.mBefore), mAfter(src.mAfter), mLink(src.mLink),  mColor(src.mColor) {
    for (std::size_t i = 0; i < ZC; i++) mAssoc[i] = src.mAssoc[i];
  }
  bool operator<(const Element& rhs) const {
      // this is an extra function needed for the AVL tree data structure to work, which only compares elements based on <
      // we can use the time function for that,
      // however we have equal times occurruing which are differentiated by the worm_at_stop variable (and can be infinite greater or smaller), which is not part of the element data structure.
      // my fix is to look at the occupancy in that case, which should be continuous. So if the "after" occupation of the current element coincides with the "before" of the rhs element,
      // then we know that the current element is before the rhs element and vice verso. 
      // the fix only works for worm variables (and not for dummies) but worm_at_stop = +1 or -1 and on-site, equal time variables only makes sense for worms anyway.
      if (time() == rhs.time()) {
        return after() == rhs.before();
      }
      else {
        return time() < rhs.time();
      }
    } 
  Element& operator=(const Element& rhs) {
    if (this == &rhs) return (*this);
    mTime = rhs.mTime;
    mBefore = rhs.mBefore;
    mAfter = rhs.mAfter;
    mLink = rhs.mLink;
    mColor = rhs.mColor;
    for (std::size_t i = 0; i < ZC; i++) mAssoc[i] = rhs.mAssoc[i];
    return *this;
  }
  friend std::ostream &operator<<( std::ostream &os, const Element& rhs) {
    os  << rhs.color() << "\t"
        << rhs.time() << "\t"
        << rhs.link() << "\t"
        << rhs.before() << "\t"
        << rhs.after();
    return (os);
  }
  friend std::istream& operator>>(std::istream& is, Element& e) {
    is >> e.mColor>> e.mTime >> e.mLink >> e.mBefore >> e.mAfter;
    return (is);
  }
  friend bool operator== (const Element& lhs, const Element& rhs) {
    return  ( (lhs.mColor == rhs.mColor) && (lhs.mLink == rhs.mLink) && (lhs.mTime == rhs.mTime) && (lhs.mBefore == rhs.mBefore) && (lhs.mAfter == rhs.mAfter) );
  }


  double time() const {return (mTime);}
  StateType before() const {return (mBefore);}
  StateType after() const {return (mAfter);}
  int color() const {return (mColor);}
  SiteIndex link() const { return mLink;}
  
  void time(const double t) {mTime=t;};
  void before(const StateType n) {mBefore = n;};
  void after(const StateType n) {mAfter = n;};
  void link(const SiteIndex l)  { mLink = l;}
  void color(const int col) {mColor = col;}
  void assoc(const iterator   v[ZC]) {
    for (size_t i = 0; i < ZC; i++) mAssoc[i] = v[i];
  }

  void print() const {
    std::cout << "\n" << this << "\tcolor : " << mColor << "\ttime : " 
              << mTime << "\tlink : " << mLink << "\tbefore : " << mBefore << "\tafter : " << mAfter;
    for (size_t j=0; j < ZC; j++) {
        if(mAssoc[j]->mLink == -1)
            std::cout << "\t" << "none";
        else
            std::cout << "\t" << mAssoc[j]->time() * mAssoc[j]->color();
    }
  }


  iterator get_assoc(SiteIndex s) { return mAssoc[s];}
  double get_assoc_time(SiteIndex s) const {return mAssoc[s]->time();}
  void set_assoc(const SiteIndex j, const iterator v) {
    mAssoc[j] = v;
  }

 private:
  double mTime;  // time of the interaction
  StateType mBefore;     // occupation on the site before the interaction
  StateType mAfter;      // occupation on the site after the interaction
  SiteIndex mLink;   // site to which element is linked
  int mColor;      // (1) boson interaction (-1) boson worm (0) dummy etc
  iterator mAssoc[ZC];   // associations; i.e. iterator to the kink on nb sites that are equal or just greater in time
};






#endif
