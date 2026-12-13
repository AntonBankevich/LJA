//
// Created by anton on 9/22/20.
//

#include "sequence.hpp"

ManagedNuclBuffer *ManagedNuclBuffer::Preallocated(ST *words, size_t nucls) {
    auto *res = new ManagedNuclBuffer();
    res->usePreallocated(words, nucls);
    return res;
}

void ManagedNuclBuffer::usePreallocated(ST *words, size_t nucls) {
    const int users = UseCount();
    VERIFY(users <= 1);
    if (owns)
        freeWords();
    setWords(words, nucls);
    owns = false;
}

ManagedNuclBuffer::~ManagedNuclBuffer() {
    if (!owns)
        setWords(nullptr, 0);
}

Sequence Sequence::compressed(const CompressionParameters &parameters) const {
    Sequence res = copy();
    struct Nucls {
        ManagedNuclBuffer &buffer;
        unsigned char get(size_t i) const {return buffer.getNucl(i);}
        void set(size_t i, unsigned char c) {buffer.setNucl(i, c);}
    } nucls{*res.data_};
    return res.Subseq(0, CompressInPlace(nucls, res.size(), parameters));
}

/**
 * @todo optimize sequence copy
 */
Sequence Sequence::operator+(const Sequence &s) const {
    if (data_ == s.data_ && rtl_ == s.rtl_ &&
        (
                (!rtl_ && this->from_ + size_ == s.from_ ) ||
                (rtl_ && this->from_ == s.from_ + s.size_)
        )
            )
    {
        return {*this, std::min(from_, s.from_), size_ + s.size_, rtl_};
    }
    if(size() + s.size_ > 100) {
        if (this->maxFreeExtension().Subseq(size()).startsWith(s)) {
            return this->maxFreeExtension().Subseq(0, size() + s.size_);
        }
        if ((!s).maxFreeExtension().Subseq(s.size_).startsWith(!*this)) {
            return !((!s).maxFreeExtension().Subseq(0, size_ + s.size_));
        }
    }
    Sequence res(size_ + s.size_, 0);
//    The nucleotides past the end of the last word stay zero, as in a buffer built from a string.
    if (res.size_ > 0)
        res.data_->data()[NuclBuffer::DataSize(res.size_) - 1] = 0;
    copyTo(*res.data_, 0);
    s.copyTo(*res.data_, size_);
    return res;
}

namespace {
//    The reverse complement of cnt (1..STN) nucleotides packed as by NuclBuffer::getBits: the order of the 2-bit groups
//    is reversed and each is complemented (c ^ 3). The bits above the cnt nucleotides are not cleared.
    NuclBuffer::ST ReverseComplementBits(NuclBuffer::ST x, size_t cnt) {
        x = ((x >> 2u) & 0x3333333333333333ULL) | ((x & 0x3333333333333333ULL) << 2u);
        x = ((x >> 4u) & 0x0F0F0F0F0F0F0F0FULL) | ((x & 0x0F0F0F0F0F0F0F0FULL) << 4u);
        x = __builtin_bswap64(x);
        x >>= (NuclBuffer::STN - cnt) << 1u;
        return ~x;
    }
}

//    In a reverse-complement view, nucleotide i is the complement of nucleotide from_ + size_ - 1 - i of the buffer.
NuclBuffer::ST Sequence::packed(size_t pos, size_t cnt) const {
    if (!rtl_)
        return data_->getBits(from_ + pos, cnt);
    const NuclBuffer::ST bits = ReverseComplementBits(data_->getBits(from_ + size_ - pos - cnt, cnt), cnt);
    return cnt == NuclBuffer::STN ? bits : bits & ((NuclBuffer::ST(1) << (cnt << 1u)) - 1u);
}

bool Sequence::operator==(const Sequence &that) const {
    if (size_ != that.size_)
        return false;
    if (data_ == that.data_ && from_ == that.from_ && rtl_ == that.rtl_)
        return true;
    for (size_t i = 0; i < size_; i += NuclBuffer::STN) {
        const size_t cnt = std::min(NuclBuffer::STN, size_ - i);
        if (packed(i, cnt) != that.packed(i, cnt))
            return false;
    }
    return true;
}

//    Word by word as operator== compares, so equal sequences hash equally.
size_t Sequence::hash() const {
    size_t res = std::hash<size_t>()(size_);
    for (size_t i = 0; i < size_; i += NuclBuffer::STN) {
        const size_t cnt = std::min(NuclBuffer::STN, size_ - i);
        res ^= std::hash<NuclBuffer::ST>()(packed(i, cnt)) + 0x9e3779b97f4a7c15ULL + (res << 6u) + (res >> 2u);
    }
    return res;
}

//    A forward view is copied with memcpy when both positions start a word, otherwise (and for a reverse-complement
//    view) a word of nucleotides at a time.
void Sequence::copyTo(NuclBuffer &dst, size_t dst_pos) const {
    const size_t STN = NuclBuffer::STN;
    size_t i = 0;
    if (!rtl_ && (from_ & (STN - 1u)) == 0 && (dst_pos & (STN - 1u)) == 0 && size_ >= STN) {
        const size_t words = size_ >> NuclBuffer::STNBits;
        memcpy(dst.data() + (dst_pos >> NuclBuffer::STNBits), data_->data() + (from_ >> NuclBuffer::STNBits),
               words * sizeof(NuclBuffer::ST));
        i = words * STN;
    }
    for (; i < size_; i += STN) {
        const size_t cnt = std::min(STN, size_ - i);
        dst.setBits(dst_pos + i, cnt, packed(i, cnt));
    }
}

