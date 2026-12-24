#include "CustomInput.h"
#include <sstream>
#include <iomanip>
#include <cmath>
#include <limits>
#include <locale>
#include "myheader.h"


// Preserve the stored float exactly when a displayed value is read back.
// Use the classic locale because FL_FLOAT_INPUT uses a decimal point.
namespace {
bool parse_float_input(const std::string& text, float& result)
{
    std::istringstream input(text);
    input.imbue(std::locale::classic());
    float parsed;
    if (!(input >> parsed) || !std::isfinite(parsed)) return false;
    input >> std::ws;
    if (!input.eof()) return false;
    // Reject nonzero inputs that underflow all the way to zero.
    if (parsed == 0.0f)
    {
        const auto exponent = text.find_first_of("eE");
        if (text.substr(0, exponent).find_first_of("123456789") != std::string::npos)
            return false;
    }
    result = parsed;
    return true;
}

bool same_float(float a, float b)
{
    return a == b && (a != 0.0f || std::signbit(a) == std::signbit(b));
}

std::string format_float_input(float value)
{
    // Try a short decimal representation first; retain enough digits to
    // round-trip. Use scientific notation for especially small/large values.
    const float magnitude = std::fabs(value);
    const bool fixed = magnitude == 0.0f ||
        (magnitude >= 1.0e-4f && magnitude < 1.0e7f);
    const int digits = std::numeric_limits<float>::max_digits10;
    std::string text;
    for (int precision = fixed ? 0 : 1;
         precision <= digits + (fixed ? 4 : 0); ++precision)
    {
        std::ostringstream output;
        output.imbue(std::locale::classic());
        if (fixed) output << std::fixed;
        else output << std::defaultfloat;
        output << std::setprecision(precision) << value;
        text = output.str();
        float parsed;
        if (parse_float_input(text, parsed) && same_float(parsed, value))
            return text;
    }
    // Fallback for unusual or nonfinite values supplied by the simulation.
    std::ostringstream output;
    output.imbue(std::locale::classic());
    output << std::defaultfloat << std::setprecision(digits) << value;
    return output.str();
}
} // namespace

CustomInput::CustomInput(int X, int Y, int W, int H, const char* L)
    : Fl_Input(X, Y, W, H, L), _value_type(CHAR_TYPE), _char_array_size(0)
{
    // 値のポインターを初期化します。
    _value_ptr.c = nullptr;
}

CustomInput::~CustomInput()
{
    // 値の更新を終了します。
    stop_polling();
}

void CustomInput::attach(int* value)
{
    // 整数の値を紐づけます。
    _value_type = INT_TYPE;
    _value_ptr.i = value;
}

void CustomInput::attach(float* value)
{
    // 浮動小数点数の値を紐づけます。
    _value_type = FLOAT_TYPE;
    _value_ptr.f = value;
}

void CustomInput::attach(char* value, size_t size)
{
    // 文字列の値を紐づけます。
    _value_type = CHAR_TYPE;
    _value_ptr.c = value;
    _char_array_size = size;
}

void CustomInput::start_polling()
{
    // 値の更新を開始します。
    Fl::add_timeout(POLLING_INTERVAL, polling_callback, this);
}

void CustomInput::stop_polling()
{
    // 値の更新を終了します。
    Fl::remove_timeout(polling_callback, this);
}

void CustomInput::polling_callback(void* v)
{
    // 引数を元の型にキャストします。
    CustomInput* widget = static_cast<CustomInput*>( v );
    // 文字列ストリームを作成します。
    std::ostringstream string_stream;

    // 外部変数の値を文字列に変換します。
    // 値の種類に応じて、処理を行います。
    switch (widget->_value_type)
    {
        // 整数の場合です。
        case INT_TYPE:
            // 整数値を文字列に変換します。
            if (widget->_value_ptr.i) string_stream << *( widget->_value_ptr.i );
            break;
            // 浮動小数点数の場合です。
        case FLOAT_TYPE:
            // Preserve precision and avoid formatting again when the text
            // already represents the current float exactly.
            if (widget->_value_ptr.f)
            {
                float displayed;
                if (parse_float_input(widget->value(), displayed) &&
                    same_float(displayed, *widget->_value_ptr.f))
                    string_stream << widget->value();
                else
                    string_stream << format_float_input(*widget->_value_ptr.f);
            }
            break;
            // 文字列の場合です。
        case CHAR_TYPE:
            if (widget->_value_ptr.c) string_stream << std::string(widget->_value_ptr.c);
            break;
    }
    // 外部変数の値が、入力フィールドと異なる場合です。
    if (string_stream.str() != widget->value())
    {
        // 入力フィールドの値を更新します。
        widget->value(string_stream.str().c_str());
    }
    // 次の更新をスケジュールします。
    Fl::repeat_timeout(POLLING_INTERVAL, polling_callback, widget);
}

int CustomInput::handle(int event)
{
    switch (event)
    {
        case FL_FOCUS:
            // 入力開始時 (フォーカス取得時) に自動更新を停止します。
            stop_polling();
            break;
        case FL_UNFOCUS:
            // 入力終了時 (フォーカス失った時) に変数を更新し、自動更新を再開します。
            update_variable_from_input();
            start_polling();
            break;
        default:
            break;
    }
    // FLTK のデフォルトのイベント ハンドリングを継続します。
    return Fl_Input::handle(event);
}

void CustomInput::update_variable_from_input()
{
    std::string input_value = this->value();
    switch (_value_type)
    {
        case INT_TYPE:
            try
            {
                int new_value = std::stoi(input_value);
                // 有効な入力の場合、値を更新します。
                *_value_ptr.i = new_value;
            }
            catch (const std::invalid_argument&)
            {
                // 無効な入力の場合、元の値を表示します。
                this->value(std::to_string(*_value_ptr.i).c_str());
            }
            catch (const std::out_of_range&)
            {
                // 入力値が範囲外の場合も、元の値を表示します。
                this->value(std::to_string(*_value_ptr.i).c_str());
            }
            break;
        case FLOAT_TYPE:
            if (_value_ptr.f)
            {
                float new_value;
                if (parse_float_input(input_value, new_value))
                {
                    *_value_ptr.f = new_value;
                    // Keep the valid text as entered. Calling value() here
                    // can clear FLTK's changed flag before its UNFOCUS handler.
                }
                else
                    this->value(format_float_input(*_value_ptr.f).c_str());
            }
            break;
        case CHAR_TYPE:
            if (_value_ptr.c && _char_array_size > 0)
            {
                // input_value の長さが配列のサイズを超えないように制限します。
                size_t copyLength = std::min(input_value.length(), _char_array_size - 1);
                // 必要な分だけコピーし、ヌル終端を保証します。
                strncpy(_value_ptr.c, input_value.c_str(), copyLength);
                _value_ptr.c[copyLength] = '\0';
            }
            break;
    }
}
