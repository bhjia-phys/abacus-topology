#include "csr_reader.h"
#include "source_base/tool_quit.h"
#include <cctype>
#include <sstream>
#include <string>

namespace
{
bool is_digit_char(const char c)
{
    return std::isdigit(static_cast<unsigned char>(c)) != 0;
}

int parse_last_int_token(const std::string& line)
{
    std::stringstream iss(line);
    std::string token;
    int value = 0;
    bool found = false;
    while (iss >> token)
    {
        size_t begin = 0;
        while (begin < token.size() && !(is_digit_char(token[begin]) || token[begin] == '-' || token[begin] == '+'))
        {
            ++begin;
        }
        if (begin == token.size())
        {
            continue;
        }
        size_t end = token.size();
        while (end > begin && !is_digit_char(token[end - 1]))
        {
            --end;
        }
        try
        {
            value = std::stoi(token.substr(begin, end - begin));
            found = true;
        }
        catch (...)
        {
        }
    }
    if (!found)
    {
        ModuleBase::WARNING_QUIT("csrFileReader::parseFile", "Failed to parse integer from line: " + line);
    }
    return value;
}
}

namespace ModuleIO
{
namespace
{
bool is_blank_line(const std::string& line)
{
    return line.find_first_not_of(" \t\r") == std::string::npos;
}

bool is_comment_line(const std::string& line)
{
    const std::size_t first = line.find_first_not_of(" \t\r");
    return first != std::string::npos && line[first] == '#';
}

bool contains_token(const std::string& line, const std::string& token)
{
    return line.find(token) != std::string::npos;
}

void read_next_payload_line(FileReader& reader)
{
    do
    {
        reader.readLine();
    } while (is_blank_line(reader.ss.str()) || is_comment_line(reader.ss.str()));
}

template <typename Tvalue>
void read_numeric_block(FileReader& reader, std::vector<Tvalue>& buffer)
{
    std::size_t count = 0;
    while (count < buffer.size())
    {
        read_next_payload_line(reader);
        while (count < buffer.size() && (reader.ss >> buffer[count]))
        {
            ++count;
        }
        if (reader.ss.fail() && !reader.ss.eof())
        {
            ModuleBase::WARNING_QUIT("csrFileReader::parseFile", "Invalid CSR numeric block");
        }
    }
}
} // namespace


// constructor
template <typename T>
csrFileReader<T>::csrFileReader(const std::string& filename) : FileReader(filename)
{
    parseFile();
}

// function to parse file
template <typename T>
void csrFileReader<T>::parseFile()
{
    // Check if file is open
    if (!isOpen())
    {
        ModuleBase::WARNING_QUIT("csrFileReader::parseFile", "File is not open");
    }

    // Both formats start with the step. Consume the second line only once.
    readLine();
    step = parse_last_int_token(ss.str());
    readLine();
    if (contains_token(ss.str(), "Matrix Dimension"))
    {
        matrixDimension = parse_last_int_token(ss.str());
        readLine();
        numberOfR = parse_last_int_token(ss.str());
    }
    else
    {
        // The title has already been read. The verbose format includes
        // the spin count and spin index before the dimensions.
        readLine();
        readLine();
        readLine();
        matrixDimension = parse_last_int_token(ss.str());
        readLine();
        numberOfR = parse_last_int_token(ss.str());
        readLine();
        read_ucell();
    }
    if (matrixDimension <= 0 || numberOfR < 0)
    {
        ModuleBase::WARNING_QUIT("csrFileReader::parseFile", "Invalid CSR dimensions");
    }

    for (int i = 0; i < numberOfR; ++i)
    {
        // Representation notes and CSR column labels are optional.
        read_next_payload_line(*this);
        std::vector<int> RCoord(3);
        int nonZero = 0;
        if (!(ss >> RCoord[0] >> RCoord[1] >> RCoord[2] >> nonZero) || nonZero < 0)
        {
            ModuleBase::WARNING_QUIT("csrFileReader::parseFile", "Invalid CSR translation record");
        }
        RCoordinates.push_back(RCoord);
        std::vector<T> csr_values(nonZero);
        std::vector<int> csr_col_ind(nonZero);
        std::vector<int> csr_row_ptr(static_cast<std::size_t>(matrixDimension) + 1);
        read_numeric_block(*this, csr_values);
        read_numeric_block(*this, csr_col_ind);
        read_numeric_block(*this, csr_row_ptr);

        if (csr_row_ptr.front() != 0 || csr_row_ptr.back() != nonZero)
        {
            ModuleBase::WARNING_QUIT("csrFileReader::parseFile", "Inconsistent CSR row pointers");
        }
        for (int row = 0; row < matrixDimension; ++row)
        {
            if (csr_row_ptr[row] > csr_row_ptr[row + 1])
            {
                ModuleBase::WARNING_QUIT("csrFileReader::parseFile", "Decreasing CSR row pointers");
            }
        }
        for (const int column : csr_col_ind)
        {
            if (column < 0 || column >= matrixDimension)
            {
                ModuleBase::WARNING_QUIT("csrFileReader::parseFile", "CSR column out of range");
            }
        }

        // create sparse matrix
        SparseMatrix<T> matrix(matrixDimension, matrixDimension);
        matrix.readCSR(csr_values, csr_col_ind, csr_row_ptr);
        sparse_matrices.push_back(matrix);
    }
}

// function to get R coordinate
template <typename T>
std::vector<int> csrFileReader<T>::getRCoordinate(int index) const
{
    if (index < 0 || index >= RCoordinates.size())
    {
        ModuleBase::WARNING_QUIT("csrFileReader::getRCoordinate", "Index out of range");
    }
    return RCoordinates[index];
}

// function to get matrix
template <typename T>
SparseMatrix<T> csrFileReader<T>::getMatrix(int index) const
{
    if (index < 0 || index >= sparse_matrices.size())
    {
        ModuleBase::WARNING_QUIT("csrFileReader::getMatrix", "Index out of range");
    }
    return sparse_matrices[index];
}

// function to get matrix using R coordinate
template <typename T>
SparseMatrix<T> csrFileReader<T>::getMatrix(int Rx, int Ry, int Rz) const
{
    for (int i = 0; i < RCoordinates.size(); i++)
    {
        if (RCoordinates[i][0] == Rx && RCoordinates[i][1] == Ry && RCoordinates[i][2] == Rz)
        {
            return sparse_matrices[i];
        }
    }
    ModuleBase::WARNING_QUIT("csrFileReader::getMatrix", "R coordinate not found");
}

// function to get matrix
template <typename T>
int csrFileReader<T>::getNumberOfR() const
{
    return numberOfR;
}

// function to get matrixDimension
template <typename T>
int csrFileReader<T>::getMatrixDimension() const
{
    return matrixDimension;
}

// function to get step
template <typename T>
int csrFileReader<T>::getStep() const
{
    return step;
}

// T of AtomPair can be double
template class csrFileReader<double>;
// ToDo: T of AtomPair can be std::complex<double>
template class csrFileReader<std::complex<double>>;

} // namespace ModuleIO
