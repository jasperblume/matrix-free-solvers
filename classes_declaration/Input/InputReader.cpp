#include "InputReader.hpp"

#include <algorithm>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace
{
    // Remove leading and trailing spaces, tabs and carriage returns
    std::string Trim(const std::string &text)
    {
        const std::size_t first = text.find_first_not_of(" \t\r");
        if (first == std::string::npos)
        {
            return "";
        }
        const std::size_t last = text.find_last_not_of(" \t\r");
        return text.substr(first, last - first + 1);
    }

    // Convert a whole string to an int; false if it is not exactly one integer
    bool ParseInt(const std::string &text, int &value)
    {
        try
        {
            std::size_t used = 0;
            value = std::stoi(text, &used);
            return used == text.size();
        }
        catch (const std::logic_error &) // std::invalid_argument or std::out_of_range
        {
            return false;
        }
    }

    // Convert a whole string to a double; false if it is not exactly one number
    bool ParseDouble(const std::string &text, double &value)
    {
        try
        {
            std::size_t used = 0;
            value = std::stod(text, &used);
            return used == text.size();
        }
        catch (const std::logic_error &)
        {
            return false;
        }
    }
} // namespace

// *******************
// *** Constructor ***
// *******************

// Read every "key = value" line of the file
InputReader::InputReader(const std::string &fileName)
    : mFileName(fileName)
{
    std::ifstream file(fileName);
    if (!file.is_open())
    {
        throw std::runtime_error("Cannot open input file '" + fileName + "'");
    }

    std::string line;
    int lineNumber = 0;
    while (std::getline(file, line))
    {
        lineNumber++;
        const std::string where = fileName + ", line " + std::to_string(lineNumber) + ": ";

        const std::string content = Trim(line.substr(0, line.find('#')));
        if (content.empty())
        {
            continue;
        }

        const std::size_t equals = content.find('=');
        if (equals == std::string::npos)
        {
            throw std::runtime_error(where + "expected 'key = value', got '" + content + "'");
        }
        const std::string key = Trim(content.substr(0, equals));
        const std::string value = Trim(content.substr(equals + 1));
        if (key.empty())
        {
            throw std::runtime_error(where + "missing key before '='");
        }
        if (!mValues.emplace(key, value).second)
        {
            throw std::runtime_error(where + "key '" + key + "' is set twice");
        }
    }
}

// *******************
// ***** Methods *****
// *******************

// Check whether the file sets a key
bool InputReader::Has(const std::string &key) const
{
    return mValues.count(key) > 0;
}

// Get a value as text
std::string InputReader::GetString(const std::string &key, const std::string &defaultValue) const
{
    return Has(key) ? mValues.at(key) : defaultValue;
}

// Get a value as an integer
int InputReader::GetInt(const std::string &key, int defaultValue) const
{
    if (!Has(key))
    {
        return defaultValue;
    }
    int value = 0;
    if (!ParseInt(mValues.at(key), value))
    {
        throw std::runtime_error(mFileName + ": '" + key + "' must be an integer, got '" + mValues.at(key) + "'");
    }
    return value;
}

// Get a value as a floating-point number
double InputReader::GetDouble(const std::string &key, double defaultValue) const
{
    if (!Has(key))
    {
        return defaultValue;
    }
    double value = 0.0;
    if (!ParseDouble(mValues.at(key), value))
    {
        throw std::runtime_error(mFileName + ": '" + key + "' must be a number, got '" + mValues.at(key) + "'");
    }
    return value;
}

// Get a value as a list of integers
std::vector<int> InputReader::GetIntList(const std::string &key, const std::vector<int> &defaultValue) const
{
    if (!Has(key))
    {
        return defaultValue;
    }
    std::vector<int> values;
    std::istringstream stream(mValues.at(key));
    std::string entry;
    while (stream >> entry)
    {
        int value = 0;
        if (!ParseInt(entry, value))
        {
            throw std::runtime_error(mFileName + ": '" + key + "' must be a list of integers, got '" + entry + "'");
        }
        values.push_back(value);
    }
    return values;
}

// Throw on the first key that the program does not know
void InputReader::CheckKeys(const std::vector<std::string> &knownKeys) const
{
    for (const auto &[key, value] : mValues)
    {
        if (std::find(knownKeys.begin(), knownKeys.end(), key) == knownKeys.end())
        {
            throw std::runtime_error(mFileName + ": unknown key '" + key + "'");
        }
    }
}
