// +---------------------------------------------------------------------+
// +                                                                     +
// + This file is part of enGrid.                                        +
// +                                                                     +
// + Copyright 2008-2014 enGits GmbH                                     +
// +                                                                     +
// + enGrid is free software: you can redistribute it and/or modify      +
// + it under the terms of the GNU General Public License as published by+
// + the Free Software Foundation, either version 3 of the License, or   +
// + (at your option) any later version.                                 +
// +                                                                     +
// + enGrid is distributed in the hope that it will be useful,           +
// + but WITHOUT ANY WARRANTY; without even the implied warranty of      +
// + MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the       +
// + GNU General Public License for more details.                         +
// +                                                                     +
// + You should have received a copy of the GNU General Public License   +
// + along with enGrid. If not, see <http://www.gnu.org/licenses/>.      +
// +                                                                     +
// +---------------------------------------------------------------------+
#ifndef TEESTREAMBUF_H
#define TEESTREAMBUF_H

#include <streambuf>

/**
 * A stream buffer that writes every character to two buffers -- cout to the output window and to a report file
 * at the same time. The second buffer is the copy: its failure (a file that could not be opened) is ignored, so
 * the stream that owns the tee never goes bad because of it.
 */
class TeeStreamBuf : public std::streambuf
{

  std::streambuf *m_First;
  std::streambuf *m_Second;

public:

  TeeStreamBuf(std::streambuf *first, std::streambuf *second) : m_First(first), m_Second(second) {}

protected:

  virtual int overflow(int c)
  {
    if (traits_type::eq_int_type(c, traits_type::eof())) {
      return traits_type::not_eof(c);
    }
    int r = m_First->sputc(traits_type::to_char_type(c));
    m_Second->sputc(traits_type::to_char_type(c));
    return r;
  }

  virtual int sync()
  {
    int r = m_First->pubsync();
    m_Second->pubsync();
    return r;
  }

};

#endif
